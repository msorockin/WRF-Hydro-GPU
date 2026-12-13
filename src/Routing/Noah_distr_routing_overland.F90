!DJG ------------------------------------------------
!DJG   SUBROUTINE OverlandRouting
!DJG ------------------------------------------------

!subroutine OverlandRouting (DT, DTRT_TER, rt_option, ixrt, jxrt,LAKE_MSKRT, &
    !           INFXSUBRT, RETDEPRT,OVROUGHRT,SOXRT, SOYRT, SFCHEADSUBRT,DHRT, &
    !           CH_NETRT, QSTRMVOLRT,LAKE_INFLORT,QBDRYRT, &
    !           QSTRMVOLTRT,QBDRYTRT, LAKE_INFLOTRT, q_sfcflx_x,q_sfcflx_y, &
    !           dist, SO8RT, SO8RT_D, &
    !           SMCTOT2,suminfxs1,suminfxsrt,smctot1,dsmctot )


!-----------------------------------------------------------------------
! Non-owning aliases to the physical overland fields.  They live in a
! separate module so overland_gpu_cache contains only scratch buffers.
! target enter/update map the real host arrays through these pointers,
! so no ogc_* <-> ovrt_data host copies are made.
!-----------------------------------------------------------------------
module overland_gpu_fields
    implicit none
    real,    pointer, contiguous, save, dimension(:,:,:) :: ov_dist, ov_slope
    integer, pointer, contiguous, save, dimension(:,:,:) :: ov_slope_idx
    real,    pointer, contiguous, save, dimension(:,:) :: ov_rough, ov_retdep
    integer, pointer, contiguous, save, dimension(:,:) :: ov_chnet, ov_lakemask
    real,    pointer, contiguous, save, dimension(:,:) :: ov_infx
    real,    pointer, contiguous, save, dimension(:,:) :: ov_head
    real,    pointer, contiguous, save, dimension(:,:) :: ov_swchan, ov_swlake
    real,    pointer, contiguous, save, dimension(:,:) :: ov_qbdry
    real,    pointer, contiguous, save, dimension(:,:) :: ov_qsfc_x, ov_qsfc_y
    real,    pointer, contiguous, save, dimension(:,:) :: ov_qacc
end module overland_gpu_fields

!-----------------------------------------------------------------------
! Persistent device-resident scratch cache for overland routing.
!-----------------------------------------------------------------------
module overland_gpu_cache
    implicit none
    logical, save :: ogc_initialized = .false.
    logical, save :: ogc_retdep_synced = .false.
    ! True when the host does not need the hourly overland routing fields:
    ! no lakes and no gwBaseSwCRT=3 channel coupling.  In that case the
    ! mutable overland state stays on the device and is only downloaded for
    ! restart/output.
    logical, save :: ogc_host_bypass = .false.
    integer, save :: ogc_ix = -1, ogc_jx = -1

    ! Internal device-resident work buffers only.
    real(8), allocatable, save, dimension(:,:) :: ogc_dh, ogc_dh_tmp, ogc_qbdry_tmp
    real,    allocatable, save, dimension(:,:) :: ogc_edge
    real(8), allocatable, save, dimension(:) :: ogc_acc_ch, ogc_acc_lake
    real,    allocatable, save, dimension(:) :: ogc_qbdryt
end module overland_gpu_cache

subroutine init_overland_gpu_cache(ix,jx,ovrt_data,q_sfcflx_x,q_sfcflx_y,qstrmvolrt_acc)
    use overland_data
    use overland_gpu_fields
    use overland_gpu_cache
    implicit none
    integer, intent(in) :: ix,jx
    type (overland_struct), intent(inout) :: ovrt_data
    real, dimension(ix,jx), intent(inout), target :: q_sfcflx_x, q_sfcflx_y
    real, dimension(ix,jx), intent(inout), target :: qstrmvolrt_acc
    integer :: i,j

    if (ogc_initialized .and. ogc_ix == ix .and. ogc_jx == jx) return

    if (ogc_initialized) then
        !$omp target exit data map(delete: ov_dist, ov_slope, ov_slope_idx, &
        !$omp& ov_rough, ov_retdep, ov_chnet, ov_lakemask, ov_infx, ov_head, &
        !$omp& ov_swchan, ov_swlake, ov_qbdry, ov_qsfc_x, ov_qsfc_y, &
        !$omp& ogc_dh, ogc_dh_tmp, ogc_qbdry_tmp, ogc_edge, &
        !$omp& ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)
        deallocate(ogc_dh, ogc_dh_tmp, ogc_qbdry_tmp, ogc_edge)
        deallocate(ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)
    endif

    ! Scratch buffers.
    allocate(ogc_dh(ix,jx), ogc_dh_tmp(ix,jx), ogc_qbdry_tmp(ix,jx))
    allocate(ogc_edge(ix,jx))
    allocate(ogc_acc_ch(1), ogc_acc_lake(1), ogc_qbdryt(1))

    ! Zero-copy aliases: these point at the arrays owned by ovrt_data
    ! (and at the two q_sfcflx arguments).  No host assignment is made.
    ov_dist      => ovrt_data%properties%distance_to_neighbor
    ov_slope     => ovrt_data%properties%surface_slope
    ov_slope_idx => ovrt_data%properties%max_surface_slope_index
    ov_rough     => ovrt_data%properties%roughness
    ov_retdep    => ovrt_data%properties%retention_depth
    ov_chnet     => ovrt_data%streams_and_lakes%ch_netrt
    ov_lakemask  => ovrt_data%streams_and_lakes%lake_mask
    ov_infx      => ovrt_data%control%infiltration_excess
    ov_head      => ovrt_data%control%surface_water_head_routing
    ov_swchan    => ovrt_data%streams_and_lakes%surface_water_to_channel
    ov_swlake    => ovrt_data%streams_and_lakes%surface_water_to_lake
    ov_qbdry     => ovrt_data%control%boundary_flux
    ov_qsfc_x    => q_sfcflx_x
    ov_qsfc_y    => q_sfcflx_y
    ov_qacc      => qstrmvolrt_acc

    ogc_acc_ch(1)  = 0.d0
    ogc_acc_lake(1)= 0.d0
    ogc_qbdryt(1)  = 0.0

    ! Static fields are mapped once.  With ogc_host_bypass the cumulative
    ! overland fields are seeded from the host once and then stay resident;
    ! otherwise the old per-hour host synchronization path is retained.
    if (ogc_host_bypass) then
       !$omp target enter data map(to: ov_dist, ov_slope, ov_slope_idx, &
       !$omp& ov_rough, ov_retdep, ov_chnet, ov_lakemask, ov_swlake, &
       !$omp& ov_qbdry, ov_qacc) &
       !$omp& map(alloc: ov_infx, ov_head, ov_swchan, ov_qsfc_x, ov_qsfc_y, &
       !$omp& ogc_dh, ogc_dh_tmp, ogc_qbdry_tmp, &
       !$omp& ogc_edge, ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)
    else
       !$omp target enter data map(to: ov_dist, ov_slope, ov_slope_idx, &
       !$omp& ov_rough, ov_retdep, ov_chnet, ov_lakemask) &
       !$omp& map(alloc: ov_infx, ov_head, ov_swchan, ov_swlake, ov_qbdry, &
       !$omp& ov_qsfc_x, ov_qsfc_y, ogc_dh, ogc_dh_tmp, ogc_qbdry_tmp, &
       !$omp& ogc_edge, ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)
    endif

    !$omp target teams distribute parallel do collapse(2)
    do j=1,jx
        do i=1,ix
            ! Channel cells use a fixed 5 mm retention depth.  Set it once
            ! here instead of rewriting it on every KRT sub-step.
            if (ov_chnet(i,j) .ge. 0) ov_retdep(i,j) = 5.0
            ogc_dh(i,j) = 0.d0
            ogc_dh_tmp(i,j) = 0.d0
            ogc_qbdry_tmp(i,j) = 0.d0
            ogc_edge(i,j) = 0.0
        enddo
    enddo
    !$omp target update to(ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)

    ogc_initialized = .true.
    ogc_ix = ix
    ogc_jx = jx
    ogc_retdep_synced = .false.

end subroutine init_overland_gpu_cache



subroutine overland_routing_gpu(ovrt_data, DT, DTRT_TER, IXRT, JXRT, q_sfcflx_x, q_sfcflx_y, qstrmvolrt_acc)
    use overland_data
    use overland_gpu_fields
    use overland_gpu_cache
    use routing_gpu_persistent, only: rg_infx_resident
#ifdef MPP_LAND
    use module_mpp_land, only: mpp_land_max_int1, sum_real1, my_id, io_id, numprocs
#endif
    implicit none

    type (overland_struct), intent(inout) :: ovrt_data
    REAL, INTENT(IN) :: DT, DTRT_TER
    integer, INTENT(IN) :: ixrt, jxrt
    real, dimension(IXRT,JXRT), intent(inout) :: q_sfcflx_x,q_sfcflx_y
    real, dimension(IXRT,JXRT), intent(inout), target :: qstrmvolrt_acc

    integer :: i,j,sfcrt_flag
    real :: pre_infx, chan1, lake1, qbdry1
    real :: post_infx, chan2, lake2, qbdry2
    real :: scale

    scale = 1.0/float(IXRT*JXRT)

    ov_qacc => qstrmvolrt_acc
    call init_overland_gpu_cache(IXRT,JXRT,ovrt_data,q_sfcflx_x,q_sfcflx_y,qstrmvolrt_acc)

    if (.not. ogc_host_bypass) then
        ! infiltration_excess is produced on the device by disagg/subsurface.
        if (.not. rg_infx_resident) then
            !$omp target update to(ov_infx)
        endif
        !$omp target update to(ov_swchan, ov_swlake, ov_qbdry)
    endif

#ifdef HYDRO_D
    ! Pre-routing mass balance on the GPU (diagnostics only).
    pre_infx = 0.
    chan1 = 0.
    lake1 = 0.
    qbdry1 = 0.
    !$omp target teams distribute parallel do collapse(2) &
    !$omp& reduction(+:pre_infx,chan1,lake1,qbdry1)
    do j=1,jxrt
        do i=1,ixrt
            pre_infx = pre_infx + ov_infx(i,j)*scale
            chan1    = chan1    + ov_swchan(i,j)*scale
            lake1    = lake1    + ov_swlake(i,j)*scale
            qbdry1   = qbdry1   + ov_qbdry(i,j)*scale
        enddo
    enddo

#ifdef MPP_LAND
    call sum_real1(pre_infx)
    call sum_real1(chan1)
    call sum_real1(lake1)
    call sum_real1(qbdry1)
    pre_infx = pre_infx/float(numprocs)
    chan1 = chan1/float(numprocs)
    lake1 = lake1/float(numprocs)
    qbdry1 = qbdry1/float(numprocs)
#endif

    ovrt_data%mass_balance%pre_infiltration_excess = pre_infx
#endif

    ! Global check for infiltration_excess > retention_depth.
    sfcrt_flag = 0
    !$omp target teams distribute parallel do collapse(2) reduction(max:sfcrt_flag)
    do j=1,jxrt
        do i=1,ixrt
            if (ov_infx(i,j) .gt. ov_retdep(i,j)) sfcrt_flag = 1
        enddo
    enddo
#ifdef MPP_LAND
    call mpp_land_max_int1(sfcrt_flag)
#endif

    if (sfcrt_flag .eq. 1) then
        call ov_rtng_gpu(ovrt_data, DT, DTRT_TER, IXRT, JXRT, q_sfcflx_x, q_sfcflx_y)
    else
        ! No routing: surface_water_head_routing = infiltration_excess on GPU.
        !$omp target teams distribute parallel do collapse(2)
        do j=1,jxrt
            do i=1,ixrt
                ov_head(i,j) = ov_infx(i,j)
            enddo
        enddo
    endif

#ifdef HYDRO_D
    ! Post-routing mass balance on the GPU.
    post_infx = 0.
    chan2 = 0.
    lake2 = 0.
    qbdry2 = 0.
    !$omp target teams distribute parallel do collapse(2) &
    !$omp& reduction(+:post_infx,chan2,lake2,qbdry2)
    do j=1,jxrt
        do i=1,ixrt
            post_infx = post_infx + ov_head(i,j)*scale
            chan2     = chan2     + ov_swchan(i,j)*scale
            lake2     = lake2     + ov_swlake(i,j)*scale
            qbdry2    = qbdry2    + ov_qbdry(i,j)*scale
        enddo
    enddo

#ifdef MPP_LAND
    call sum_real1(post_infx)
    call sum_real1(chan2)
    call sum_real1(lake2)
    call sum_real1(qbdry2)
    post_infx = post_infx/float(numprocs)
    chan2 = chan2/float(numprocs)
    lake2 = lake2/float(numprocs)
    qbdry2 = qbdry2/float(numprocs)
#endif

    ovrt_data%mass_balance%post_infiltration_excess = post_infx

#ifdef MPP_LAND
    if(my_id .eq. IO_id) then
#endif
        print *, "OV Routing Mass Bal: "
        print *, "WB_OV!InfxsDiff", ovrt_data%mass_balance%post_infiltration_excess - ovrt_data%mass_balance%pre_infiltration_excess
        print *, "WB_OV!Infxs1", ovrt_data%mass_balance%pre_infiltration_excess
        print *, "WB_OV!Infxs2", ovrt_data%mass_balance%post_infiltration_excess
        print *, "WB_OV!ChaninDiff", chan2-chan1
        print *, "WB_OV!Chanin1", chan1
        print *, "WB_OV!Chanin2", chan2
        print *, "WB_OV!LakeinDiff", lake2-lake1
        print *, "WB_OV!Lakein1", lake1
        print *, "WB_OV!Lakein2", lake2
        print *, "WB_OV!QbdryDiff", qbdry2-qbdry1
        print *, "WB_OV!Qbdry1", qbdry1
        print *, "WB_OV!Qbdry2", qbdry2
        print *, "WB_OV!Residual", (ovrt_data%mass_balance%post_infiltration_excess - ovrt_data%mass_balance%pre_infiltration_excess)&
            -(chan2-chan1) -(lake2 - lake1) - (qbdry2 - qbdry1)
#ifdef MPP_LAND
    endif
#endif
#endif

    if (.not. ogc_host_bypass) then
        ! One device -> host transfer of the fields needed by the next CPU blocks.
        !$omp target update from(ov_head, ov_swchan, ov_swlake, ov_qbdry, &
        !$omp& ov_qsfc_x, ov_qsfc_y)
    endif

    if (.not. ogc_retdep_synced) then
        !$omp target update from(ov_retdep)
        ogc_retdep_synced = .true.
    endif

end subroutine overland_routing_gpu


subroutine OverlandRouting( &
    ovrt_data, & ! overland data structure
    DT, &
    DTRT_TER, &
    rt_option, &
    ixrt, &       ! routing grid x size
    jxrt, &      ! routing grid y size
    q_sfcflx_x, &! accumulated x flux
    q_sfcflx_y, &! accumulated y flux
    qstrmvolrt_acc &! accumulated channel inflow
    )
#ifdef MPP_LAND
    use module_mpp_land, only:  mpp_land_max_int1,  sum_real1, my_id, io_id, numprocs
    use overland_data
#endif
    implicit none

    type (overland_struct), intent(inout) :: ovrt_data
    REAL, INTENT(IN) :: DT, DTRT_TER
    integer, INTENT(IN) :: ixrt, jxrt, rt_option
    !REAL, INTENT(out), DIMENSION(IXRT,JXRT)   :: SFCHEADSUBRT  ! moved into overland_data%control
    real, dimension(IXRT,JXRT), intent(inout) :: q_sfcflx_x,q_sfcflx_y
    real, dimension(IXRT,JXRT), intent(inout), target :: qstrmvolrt_acc

    ! REMOVED VARIABLES
    !INTEGER, INTENT(INOUT), DIMENSION(IXRT,JXRT) :: LAKE_MSKRT

    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT)   :: INFXSUBRT,  &
        !          RETDEPRT,OVROUGHRT,SOXRT, SOYRT
    !REAL, INTENT(OUT), DIMENSION(IXRT,JXRT) :: SFCHEADSUBRT,DHRT
    !INTEGER, INTENT(IN), DIMENSION(IXRT,JXRT) :: CH_NETRT
    !REAL, INTENT(INOUT), DIMENSION(IXRT,JXRT) :: QSTRMVOLRT,LAKE_INFLORT,QBDRYRT, &
        !         QSTRMVOLTRT,QBDRYTRT, LAKE_INFLOTRT, q_sfcflx_x,q_sfcflx_y

    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT,9):: dist
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT,8)  :: SO8RT
    !INTEGER SO8RT_D(IXRT,JXRT,3)

    integer  :: i,j


    !real            :: smctot2,smctot1,dsmctot
    !real            :: suminfxsrt,suminfxs1
    ! local variable
    real            :: chan_in1,chan_in2
    real            :: lake_in1,lake_in2
    real            :: qbdry1,qbdry2
    integer :: sfcrt_flag

#ifdef _OPENMP_GPU
    if (rt_option == 1) then
        call overland_routing_gpu(ovrt_data, DT, DTRT_TER, IXRT, JXRT, q_sfcflx_x, q_sfcflx_y, qstrmvolrt_acc)
        return
    endif
#endif

    !DJG Third, Call Overland Flow Routing Routine...
#ifdef HYDRO_D
    print *, "Beginning OV_routing..."
    print *, "Routing method is ",rt_option, " direction."
#endif

    !DJG debug...OV Routing...
    ovrt_data%mass_balance%pre_infiltration_excess = 0.
    chan_in1=0.
    lake_in1=0.
    qbdry1=0.
    do i=1,IXRT
        do j=1,JXRT
            ovrt_data%mass_balance%pre_infiltration_excess = &
                ovrt_data%mass_balance%pre_infiltration_excess + ( ovrt_data%control%infiltration_excess(I,J)/float(IXRT*JXRT) )
            chan_in1 = chan_in1 + ( ovrt_data%streams_and_lakes%surface_water_to_channel(I,J)/float(IXRT*JXRT) )
            lake_in1 = lake_in1 + ( ovrt_data%streams_and_lakes%surface_water_to_lake(I,J)/float(IXRT*JXRT) )
            qbdry1 = qbdry1 + ( ovrt_data%control%boundary_flux(I,J)/float(IXRT*JXRT) )
        end do
    end do

#ifdef MPP_LAND
    ! not tested
    CALL sum_real1(ovrt_data%mass_balance%pre_infiltration_excess)
    CALL sum_real1(chan_in1)
    CALL sum_real1(lake_in1)
    CALL sum_real1(qbdry1)
    ovrt_data%mass_balance%pre_infiltration_excess = ovrt_data%mass_balance%pre_infiltration_excess/float(numprocs)
    chan_in1 = chan_in1/float(numprocs)
    lake_in1 = lake_in1/float(numprocs)
    qbdry1 = qbdry1/float(numprocs)
#endif


    !DJG.7.20.2007 - Global check for infxs>retdep & skip if not...(set sfcrt_flag)
    !DJG.7.20.2007 - this check will skip ov rtng when no flow is present...

    sfcrt_flag = 0

    do j=1,jxrt
        do i=1,ixrt
            if( ovrt_data%control%infiltration_excess(i,j) .gt. ovrt_data%properties%retention_depth(i,j) ) then
                sfcrt_flag = 1
                exit
            end if
        end do
        if(sfcrt_flag .eq. 1) exit
    end do

#ifdef MPP_LAND
    call mpp_land_max_int1(sfcrt_flag)
#endif
    !DJG.7.20.2007 - Global check for infxs>retdep & skip if not...(IF)

    if (sfcrt_flag.eq.1) then  !If/then for sfc_rt check...
#ifdef HYDRO_D
        write(6,*) "calling OV_RTNG "
#endif
        CALL OV_RTNG(           &
            ovrt_data, &
            DT,                   &
            DTRT_TER,             &
            IXRT,                 &
            JXRT,                 &
            rt_option,            &
            q_sfcflx_x,           &
            q_sfcflx_y)
    else
        ovrt_data%control%surface_water_head_routing = ovrt_data%control%infiltration_excess
#ifdef HYDRO_D
        print *, "No water to route overland..."
#endif
    end if  !Endif for sfc_rt check...

    !DJG.7.20.2007 - Global check for infxs>retdep & skip if not...(ENDIF)

#ifdef HYDRO_D
    print *, "OV routing called and returned..."
#endif

    !DJG Debug...OV Routing...
    ovrt_data%mass_balance%post_infiltration_excess = 0.
    chan_in2=0.
    lake_in2=0.
    qbdry2=0.
    do i=1,IXRT
        do j=1,JXRT
            ovrt_data%mass_balance%post_infiltration_excess = &
                ovrt_data%mass_balance%post_infiltration_excess + (ovrt_data%control%surface_water_head_routing(I,J)/float(IXRT*JXRT))
            chan_in2=chan_in2 + (ovrt_data%streams_and_lakes%surface_water_to_channel(I,J)/float(IXRT*JXRT))
            lake_in2=lake_in2 + (ovrt_data%streams_and_lakes%surface_water_to_lake(I,J)/float(IXRT*JXRT))
            qbdry2=qbdry2 + (ovrt_data%control%boundary_flux(I,J)/float(IXRT*JXRT))
        end do
    end do
#ifdef MPP_LAND
    ! not tested
    CALL sum_real1(ovrt_data%mass_balance%post_infiltration_excess)
    CALL sum_real1(chan_in2)
    CALL sum_real1(lake_in2)
    CALL sum_real1(qbdry2)
    ovrt_data%mass_balance%post_infiltration_excess = ovrt_data%mass_balance%post_infiltration_excess/float(numprocs)
    chan_in2 = chan_in2/float(numprocs)
    lake_in2 = lake_in2/float(numprocs)
    qbdry2 = qbdry2/float(numprocs)
#endif

#ifdef HYDRO_D
#ifdef MPP_LAND
    if(my_id .eq. IO_id) then
#endif
        print *, "OV Routing Mass Bal: "
        print *, "WB_OV!InfxsDiff", ovrt_data%mass_balance%post_infiltration_excess - ovrt_data%mass_balance%pre_infiltration_excess
        print *, "WB_OV!Infxs1", ovrt_data%mass_balance%pre_infiltration_excess
        print *, "WB_OV!Infxs2", ovrt_data%mass_balance%post_infiltration_excess
        print *, "WB_OV!ChaninDiff", chan_in2-chan_in1
        print *, "WB_OV!Chanin1", chan_in1
        print *, "WB_OV!Chanin2", chan_in2
        print *, "WB_OV!LakeinDiff", lake_in2-lake_in1
        print *, "WB_OV!Lakein1", lake_in1
        print *, "WB_OV!Lakein2", lake_in2
        print *, "WB_OV!QbdryDiff", qbdry2-qbdry1
        print *, "WB_OV!Qbdry1", qbdry1
        print *, "WB_OV!Qbdry2", qbdry2
        print *, "WB_OV!Residual", (ovrt_data%mass_balance%post_infiltration_excess - ovrt_data%mass_balance%pre_infiltration_excess)&
            -(chan_in2-chan_in1) -(lake_in2 - lake_in1) - (qbdry2 - qbdry1)
#ifdef MPP_LAND
    endif
#endif
#endif


end subroutine OverlandRouting

!DJG ------------------------------------------------
!DJG   SUBROUTINE OV_RTNG
!DJG ------------------------------------------------

!SUBROUTINE OV_RTNG(DT,DTRT_TER,IXRT,JXRT,INFXSUBRT,      &
    !  SFCHEADSUBRT,DHRT,CH_NETRT,RETDEPRT,OVROUGHRT,      &
    !  QSTRMVOLRT,QBDRYRT,QSTRMVOLTRT,QBDRYTRT,SOXRT,     &
    !  SOYRT,dist,LAKE_MSKRT,LAKE_INFLORT,LAKE_INFLOTRT,  &
    !  SO8RT,SO8RT_D,rt_option,q_sfcflx_x,q_sfcflx_y)

subroutine ov_rtng( &
        ovrt_data, &
        DT, &
        DTRT_TER, &
        IXRT, &
        JXRT, &
        rt_option, &
        q_sfcflx_x, &
        q_sfcflx_y &
        )

    !yyww
#ifdef MPP_LAND
    use module_mpp_land, only: left_id,down_id,right_id, &
        up_id,mpp_land_com_real, my_id, &
        mpp_land_sync
#endif
    use overland_data
    IMPLICIT NONE

    !DJG --------DECLARATIONS----------------------------

    type (overland_struct), intent(inout) :: ovrt_data
    INTEGER, INTENT(IN)			:: IXRT,JXRT
    REAL, INTENT(IN)			:: DT,DTRT_TER
    integer, intent(in) :: rt_option

    !INTEGER, INTENT(IN), DIMENSION(IXRT,JXRT) :: CH_NETRT
    !INTEGER, INTENT(IN), DIMENSION(IXRT,JXRT) :: LAKE_MSKRT
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT)	:: INFXSUBRT
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT)	:: SOXRT
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT)	:: SOYRT
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT,9):: dist
    !REAL, INTENT(INOUT), DIMENSION(IXRT,JXRT)	:: RETDEPRT
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT)	:: OVROUGHRT

    !REAL, INTENT(OUT), DIMENSION(IXRT,JXRT)	:: SFCHEADSUBRT
    !REAL, INTENT(OUT), DIMENSION(IXRT,JXRT)	:: DHRT

    !REAL, INTENT(INOUT), DIMENSION(IXRT,JXRT) :: QSTRMVOLRT
    !REAL, INTENT(INOUT), DIMENSION(IXRT,JXRT) :: LAKE_INFLORT
    !REAL, INTENT(INOUT), DIMENSION(IXRT,JXRT) :: QBDRYRT
    REAL, INTENT(INOUT), DIMENSION(IXRT,JXRT) :: q_sfcflx_x,q_sfcflx_y
    !REAL, INTENT(INOUT)     :: QSTRMVOLTRT,QBDRYTRT,LAKE_INFLOTRT
    !REAL, INTENT(IN), DIMENSION(IXRT,JXRT,8)  :: SO8RT

    !DJG Local Variables

    INTEGER :: KRT,I,J,ct

    REAL, DIMENSION(IXRT,JXRT)	:: INFXS_FRAC
    REAL	:: DT_FRAC,SUM_INFXS,sum_head
    LOGICAL :: gpu_ok
    REAL(8), ALLOCATABLE, DIMENSION(:,:) :: DH, DH_tmp, QBDRY_tmp
    REAL,    ALLOCATABLE, DIMENSION(:,:) :: edge_adjust
    !INTEGER SO8RT_D(IXRT,JXRT,3), rt_option

    !DJG ----------------------------------------------------------------------
    ! DJG BEGIN 1-D or 2-D OVERLAND FLOW ROUTING LOOP
    !DJG ---------------------------------------------------------------------
    !DJG  Loop over 'routing time step'
    !DJG  Compute the number of time steps based on NOAH DT and routing DTRT_TER

    DT_FRAC=INT(DT/DTRT_TER)

#ifdef _OPENMP_GPU
    if (rt_option == 1) then
        call ov_rtng_gpu(ovrt_data, DT, DTRT_TER, IXRT, JXRT, q_sfcflx_x, q_sfcflx_y)
        return
    endif
#endif

    gpu_ok = .false.
    ALLOCATE(DH(IXRT,JXRT), DH_tmp(IXRT,JXRT), QBDRY_tmp(IXRT,JXRT))
    ALLOCATE(edge_adjust(IXRT,JXRT))

#ifdef HYDRO_D
    write(6,*) "OV_RTNG  DT_FRAC, DT, DTRT_TER",DT_FRAC, DT, DTRT_TER
    write(6,*) "IXRT, JXRT = ",ixrt,jxrt
#endif

    !DJG NOTE: Applying all infiltration excess water at once then routing
    !DJG       Pre-existing SFHEAD gets combined with Precip. in the
    !DJG       calculation of INFXS1 during subroutine SRT.f.
    !DJG debug


    !DJG Assign all infiltration excess to surface head...
    ovrt_data%control%surface_water_head_routing=ovrt_data%control%infiltration_excess

    !DJG Divide infiltration excess over all routing time-steps
    !	     INFXS_FRAC=INFXSUBRT/(DT/DTRT_TER)

    !DJG Set flux accumulation fields to 0. before each loop...
    q_sfcflx_x = 0.
    q_sfcflx_y = 0.
    ct =0


    !DJG Execute routing time-step loop...


    DO KRT=1,DT_FRAC

        DO J=1,JXRT
            DO I=1,IXRT

                !DJG Removed 4_29_05, sfhead now updated in route_overland subroutine...
                !           SFCHEADSUBRT(I,J)=SFCHEADSUBRT(I,J)+DHRT(I,J)
                !!           SFCHEADSUBRT(I,J)=SFCHEADSUBRT(I,J)+DHRT(I,J)+INFXS_FRAC(I,J)
                !           DHRT(I,J)=0.

                !DJG ERROR Check...

                IF (ovrt_data%control%surface_water_head_routing(I,J).lt.0.) THEN
#ifdef HYDRO_D
                    print *, "ywcheck 2 ERROR!!!: Neg. Surface Head Value at (i,j):",    &
                        i,j,ovrt_data%control%surface_water_head_routing(I,J)
                    print *, "RETDEPRT(I,J) = ",ovrt_data%properties%retention_depth(I,J), "KRT=",KRT
                    print *, "INFXSUBRT(i,j)=",ovrt_data%control%infiltration_excess(i,j)
                    print *, "jxrt=",jxrt," ixrt=",ixrt
#endif
                END IF

                !DJG Remove surface water from channel cells
                !DJG Channel inflo cells specified as nonzeros from CH_NET
                !DJG 9/16/04  Channel Extractions Removed until stream model implemented...



                !yw            IF (CH_NETRT(I,J).ne.-9999) THEN
                IF (ovrt_data%streams_and_lakes%CH_NETRT(I,J).ge.0) THEN
                    ct = ct +1

                    !DJG Temporary test to up the retention depth of channel grid cells to 'soak'
                    !more water into valleys....set retdep = retdep*100 (=5 mm)

                    !	     RETDEPRT(I,J) = RETDEPRT(I,J) * 100.0    !DJG TEMP HARDWIRE!!!!
                    !	     RETDEPRT(I,J) = 10.0    !DJG TEMP HARDWIRE!!!!

                    ! AD hardwire to force channel retention depth to be 5mm.
                    ovrt_data%properties%retention_depth(I,J) = 5.0

                    IF (ovrt_data%control%surface_water_head_routing(I,J) .GT. ovrt_data%properties%retention_depth(I,J)) THEN
                        !!               QINFLO(CH_NET(I,J)=QINFLO(CH_NET(I,J)+SFCHEAD(I,J) - RETDEPRT(I,J)
                        ovrt_data%streams_and_lakes%accumulated_surface_water_to_channel = ovrt_data%streams_and_lakes%accumulated_surface_water_to_channel + &
                            (ovrt_data%control%surface_water_head_routing(I,J) - ovrt_data%properties%retention_depth(I,J))
                        ovrt_data%streams_and_lakes%surface_water_to_channel(I,J) = ovrt_data%streams_and_lakes%surface_water_to_channel(I,J) + &
                            (ovrt_data%control%surface_water_head_routing(I,J) - ovrt_data%properties%retention_depth(I,J))

                        ! if(QSTRMVOLRT(I,J) .gt. 0) then
                        !     print *, "QSTRVOL GT 0", QSTRMVOLRT(I,J),I,J
                        !  endif

                        ovrt_data%control%surface_water_head_routing(I,J) = ovrt_data%properties%retention_depth(I,J)
                    END IF
                END IF

                !DJG Lake inflow withdrawl from surface head...(4/29/05)


                IF (ovrt_data%streams_and_lakes%lake_mask(I,J) .gt. 0) THEN
                    IF (ovrt_data%control%surface_water_head_routing(I,J) .GT. ovrt_data%properties%retention_depth(I,J)) THEN
                        ovrt_data%streams_and_lakes%accumulated_surface_water_to_lake = ovrt_data%streams_and_lakes%accumulated_surface_water_to_lake + &
                            (ovrt_data%control%surface_water_head_routing(I,J) - ovrt_data%properties%retention_depth(I,J))
                        ovrt_data%streams_and_lakes%surface_water_to_lake(I,J) = ovrt_data%streams_and_lakes%surface_water_to_lake(I,J) + &
                            (ovrt_data%control%surface_water_head_routing(I,J)- ovrt_data%properties%retention_depth(I,J))
                        ovrt_data%control%surface_water_head_routing(I,J) = ovrt_data%properties%retention_depth(I,J)
                    END IF
                END IF



            END DO
        END DO

        !yw check         call MPP_LAND_COM_REAL(QSTRMVOLRT,IXRT,JXRT,99)
        !DJG----------------------------------------------------------------------
        !DJG CALL OVERLAND FLOW ROUTING SUBROUTINE
        !DJG----------------------------------------------------------------------

        !DJG Debug...


        if(rt_option .eq. 1) then
            CALL ROUTE_OVERLAND1(DTRT_TER, &
                ovrt_data%properties%distance_to_neighbor, &
                ovrt_data%control%surface_water_head_routing, &
                ovrt_data%control%DHRT, &
                ovrt_data%properties%surface_slope_x,   &
                ovrt_data%properties%surface_slope_y, &
                ovrt_data%properties%retention_depth, &
                ovrt_data%properties%roughness, &
                IXRT, JXRT, &
                ovrt_data%control%boundary_flux, &
                ovrt_data%control%boundary_flux_total,    &
                ovrt_data%properties%surface_slope, &
                ovrt_data%properties%max_surface_slope_index, &
                q_sfcflx_x, q_sfcflx_y, &
                DH, DH_tmp, QBDRY_tmp, edge_adjust, gpu_ok)
        else
            CALL ROUTE_OVERLAND2(DTRT_TER, &
                ovrt_data%properties%distance_to_neighbor, &
                ovrt_data%control%surface_water_head_routing, &
                ovrt_data%control%DHRT, &
                ovrt_data%properties%surface_slope_x, &
                ovrt_data%properties%surface_slope_y, &
                ovrt_data%properties%retention_depth, &
                ovrt_data%properties%roughness, &
                IXRT, JXRT, &
                ovrt_data%control%boundary_flux, &
                ovrt_data%control%boundary_flux_total,  &
                q_sfcflx_x,q_sfcflx_y)
        end if

    END DO          ! END routing time steps

    DEALLOCATE(DH, DH_tmp, QBDRY_tmp, edge_adjust)

#ifdef HYDRO_D
    print *, "End of OV_routing call..."
#endif

    !----------------------------------------------------------------------
    ! END OVERLAND FLOW ROUTING LOOP
    !     CHANNEL ROUTING TO FOLLOW
    !----------------------------------------------------------------------

    !DJG ----------------------------------------------------------------
END SUBROUTINE OV_RTNG

!-----------------------------------------------------------------------
! GPU implementation of overland routing for rt_option == 1.
! All 2D/3D fields are copied to local arrays once per hourly call and
! stay resident on the device for the whole KRT loop.
!-----------------------------------------------------------------------
subroutine ov_rtng_gpu(ovrt_data, DT, DTRT_TER, IXRT, JXRT, q_sfcflx_x, q_sfcflx_y)
    use overland_data
    use overland_gpu_fields
    use overland_gpu_cache
    implicit none

    type (overland_struct), intent(inout) :: ovrt_data
    INTEGER, INTENT(IN) :: IXRT,JXRT
    REAL,    INTENT(IN) :: DT,DTRT_TER
    REAL,    INTENT(INOUT), DIMENSION(IXRT,JXRT) :: q_sfcflx_x,q_sfcflx_y

    INTEGER :: KRT,I,J
    REAL    :: DT_FRAC

    DT_FRAC = INT(DT/DTRT_TER)

    ! The caller has already updated infiltration_excess and the current
    ! channel/lake/boundary fields on the persistent device aliases.
    !$omp target teams distribute parallel do collapse(2)
    do j=1,JXRT
        do i=1,IXRT
            ov_head(i,j) = ov_infx(i,j)
            ov_swchan(i,j) = 0.0
            ov_qsfc_x(i,j) = 0.0
            ov_qsfc_y(i,j) = 0.0
        enddo
    enddo

    ogc_acc_ch(1) = 0.d0
    ogc_acc_lake(1) = 0.d0
    ogc_qbdryt(1) = ovrt_data%control%boundary_flux_total
    !$omp target update to(ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)

    DO KRT=1,DT_FRAC

        ! Channel/lake extraction runs synchronously; retention_depth for
        ! channel cells was set once in init_overland_gpu_cache.
        !$omp target teams distribute parallel do collapse(2)
        DO J=1,JXRT
            DO I=1,IXRT

                IF (ov_chnet(I,J) .ge. 0) THEN
                    IF (ov_head(I,J) .GT. ov_retdep(I,J)) THEN
                        !$omp atomic update
                        ogc_acc_ch(1) = ogc_acc_ch(1) + (ov_head(I,J) - ov_retdep(I,J))
                        ov_swchan(I,J) = ov_swchan(I,J) + (ov_head(I,J) - ov_retdep(I,J))
                        ov_head(I,J) = ov_retdep(I,J)
                    END IF
                END IF

                IF (ov_lakemask(I,J) .gt. 0) THEN
                    IF (ov_head(I,J) .GT. ov_retdep(I,J)) THEN
                        !$omp atomic update
                        ogc_acc_lake(1) = ogc_acc_lake(1) + (ov_head(I,J) - ov_retdep(I,J))
                        ov_swlake(I,J) = ov_swlake(I,J) + (ov_head(I,J) - ov_retdep(I,J))
                        ov_head(I,J) = ov_retdep(I,J)
                    END IF
                END IF

            END DO
        END DO

        CALL ROUTE_OVERLAND1(DTRT_TER, &
            ov_dist, &
            ov_head, &
            ov_head, &
            ov_head, &
            ov_head, &
            ov_retdep, &
            ov_rough, &
            IXRT, JXRT, &
            ov_qbdry, &
            ovrt_data%control%boundary_flux_total, &
            ov_slope, &
            ov_slope_idx, &
            ov_qsfc_x, ov_qsfc_y, &
            ogc_dh, ogc_dh_tmp, ogc_qbdry_tmp, ogc_edge, .true.)

    END DO

    if (ogc_host_bypass) then
        ! Accumulate the hourly channel inflow on the device.  The host
        ! mirror QSTRMVOLRT_ACC is refreshed only for restart/output.
        !$omp target teams distribute parallel do collapse(2)
        do j=1,JXRT
            do i=1,IXRT
                ov_qacc(i,j) = ov_qacc(i,j) + ov_swchan(i,j)
            enddo
        enddo
    endif

    ! Read back the accumulators after the synchronous KRT loop.
    !$omp target update from(ogc_acc_ch, ogc_acc_lake, ogc_qbdryt)

    ovrt_data%streams_and_lakes%accumulated_surface_water_to_channel = &
        ovrt_data%streams_and_lakes%accumulated_surface_water_to_channel + ogc_acc_ch(1)
    ovrt_data%streams_and_lakes%accumulated_surface_water_to_lake = &
        ovrt_data%streams_and_lakes%accumulated_surface_water_to_lake + ogc_acc_lake(1)
    ovrt_data%control%boundary_flux_total = ogc_qbdryt(1)

end subroutine ov_rtng_gpu


!DJG ----------------------------------------------------------------

!DJG     SUBROUTINE ROUTE_OVERLAND1
!DJG ----------------------------------------------------------------

SUBROUTINE ROUTE_OVERLAND1(dt,                                &
        &          gsize,h,qsfc,sox,soy,                                   &
        &     retent_dep,dist_rough,XX,YY,QBDRY,QBDRYT,SO8RT,SO8RT_D,      &
        &     q_sfcflx_x,q_sfcflx_y,                                       &
        &     DH, DH_tmp, QBDRY_tmp, edge_adjust, gpu_ok)
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    !  Subroutine to route excess rainfall over the watershed
    !     using a 2d diffusion routing scheme.
    !
    !  Called from: main.f
    !
    !      Will try to formulate this to be called from NOAH
    !
    !  Returns: qsfc=DQOV   which in turn becomes DH in head calc.
    !
    !  Created:  Adaptded from CASC2D source code
    !  NOTE: dh from original code has been replaced by qsfc
    !        dhh replaced by qqsfc
    !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

#ifdef MPP_LAND
    use module_mpp_land, only: left_id,down_id,right_id, &
        up_id,mpp_land_com_real, my_id, mpp_land_com_real8,&
        mpp_land_sync, numprocs
#endif
    use overland_gpu_cache

    IMPLICIT NONE


    !! Declare Passed variables

    INTEGER, INTENT(IN) :: XX,YY
    REAL, INTENT(IN) :: dt, gsize(xx,yy,9)

    !! Declare passed arrays

    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: h
    REAL, INTENT(IN), DIMENSION(XX,YY) :: qsfc
    REAL, INTENT(IN), DIMENSION(XX,YY) :: sox
    REAL, INTENT(IN), DIMENSION(XX,YY) :: soy
    REAL, INTENT(IN), DIMENSION(XX,YY) :: retent_dep
    REAL, INTENT(IN), DIMENSION(XX,YY) :: dist_rough
    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: QBDRY
    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: q_sfcflx_x, q_sfcflx_y
    REAL, INTENT(INOUT) :: QBDRYT
    REAL, INTENT(IN), DIMENSION(XX,YY,8) :: SO8RT
    REAL*8, DIMENSION(XX,YY), INTENT(INOUT) :: QBDRY_tmp, DH
    REAL*8, DIMENSION(XX,YY), INTENT(INOUT) :: DH_tmp
    REAL, DIMENSION(XX,YY), INTENT(INOUT) :: edge_adjust ! mm
    LOGICAL, INTENT(IN) :: gpu_ok

    !!! Declare Local Variables

    REAL :: dhdx,dhdy,alfax,alfay
    REAL :: hh53,qqsfc,hh,dt_new,hmax
    REAL :: sfx,sfy,sfx_max,sfx_c
    REAL :: tmp_adjust

    INTEGER :: i,j
    REAL IXX8,IYY8
    INTEGER  IXX0,JYY0,index, SO8RT_D(XX,YY,3)
    REAL :: tmp_gsize, hsum
    INTEGER :: my_left_id, my_right_id, my_up_id, my_down_id
    INTEGER :: k, nedge
    REAL :: adj, dh_new
    LOGICAL :: multi_proc

    !!! Initialize variables

#ifdef MPP_LAND
    my_left_id  = left_id
    my_right_id = right_id
    my_up_id    = up_id
    my_down_id  = down_id
#else
    my_left_id  = -1
    my_right_id = -1
    my_up_id    = -1
    my_down_id  = -1
#endif
#ifdef MPP_LAND
    multi_proc = (numprocs > 1)
#else
    multi_proc = .false.
#endif

    !!! Begin Routing of Excess Rainfall over the Watershed

    if (.not. gpu_ok) then
        DH = 0.d0
        DH_tmp = 0.d0
        QBDRY_tmp = 0.d0
    endif

    !!! Loop to route water
    !$omp target teams distribute parallel do collapse(2) &
    !$omp& private(IXX0,JYY0,index,tmp_gsize,sfx,sfx_max,sfx_c,hmax,alfax,hh,hh53,qqsfc,tmp_adjust) &
    !$omp& if(gpu_ok)
    do j=2,YY-1
        do i=2,XX-1
            if (h(I,J).GT.retent_dep(I,J)) then
                IXX0 = SO8RT_D(i,j,1)
                JYY0 = SO8RT_D(i,j,2)
                index = SO8RT_D(i,j,3)
                tmp_gsize = 1.0/gsize(i,j,index)
                sfx = so8RT(i,j,index)-(h(IXX0,JYY0)-h(i,j))*0.001*tmp_gsize
                hmax = h(i,j)*0.001  !Specify max head for mass flux limit...
                if(sfx .lt. 1E-20) then
                    IXX0 = -1
                    JYY0 = -1
                    sfx_max = 0.0

                    sfx_c = so8rt(i,j,1) - (h(i,j+1)-h(i,j))*0.001/gsize(i,j,1)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i
                        JYY0 = j+1
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,2) - (h(i+1,j+1)-h(i,j))*0.001/gsize(i,j,2)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i+1
                        JYY0 = j+1
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,3) - (h(i+1,j)-h(i,j))*0.001/gsize(i,j,3)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i+1
                        JYY0 = j
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,4) - (h(i+1,j-1)-h(i,j))*0.001/gsize(i,j,4)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i+1
                        JYY0 = j-1
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,5) - (h(i,j-1)-h(i,j))*0.001/gsize(i,j,5)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i
                        JYY0 = j-1
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,6) - (h(i-1,j-1)-h(i,j))*0.001/gsize(i,j,6)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i-1
                        JYY0 = j-1
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,7) - (h(i-1,j)-h(i,j))*0.001/gsize(i,j,7)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i-1
                        JYY0 = j
                        sfx_max = sfx_c
                    endif

                    sfx_c = so8rt(i,j,8) - (h(i-1,j+1)-h(i,j))*0.001/gsize(i,j,8)
                    if (sfx_c .gt. 0.0 .and. sfx_max .lt. sfx_c) then
                        IXX0 = i-1
                        JYY0 = j+1
                        sfx_max = sfx_c
                    endif

                    sfx = sfx_max
                end if
                if(IXX0 > 0) then  ! do the rest if the lowest grid can be found.
                    if(sfx .lt. 1E-20) then
#ifdef HYDRO_D
                        print*, "Message: sfx reset to 1E-20. sfx =",sfx
                        print*, "i,j,index,IXX0,JYY0",i,j,index,IXX0,JYY0
                        print*, "so8RT(i,j,index), h(IXX0,JYY0), h(i,j), gsize(i,j,index) ", &
                            so8RT(i,j,index), h(IXX0,JYY0), h(i,j), gsize(i,j,index)
#endif
                        sfx = 1E-20
                    end if
                    alfax = sqrt(sfx) / dist_rough(i,j)
                    hh=(h(i,j)-retent_dep(i,j)) * 0.001
                    hh53=hh**(5./3.)

                    ! Calculate q-flux...
                    qqsfc = alfax*hh53*dt * tmp_gsize

                    !Courant check (simple mass limit on overland flow)...
                    if (qqsfc.ge.(hmax*dt*tmp_gsize)) qqsfc = hmax*dt*tmp_gsize

                    ! Accumulate directional fluxes on routing subgrid...
                    if (IXX0.gt.i) then
                        q_sfcflx_x(I,J) = q_sfcflx_x(I,J) + qqsfc * &
                            (1.0 - 0.5 * (ABS(j-JYY0)))
                    else if (IXX0.lt.i) then
                        q_sfcflx_x(I,J) = q_sfcflx_x(I,J) - 1.0 * &
                            qqsfc * (1.0 - 0.5 * (ABS(j-JYY0)))
                    else
                        q_sfcflx_x(I,J) = q_sfcflx_x(I,J) + 0.
                    end if
                    if (JYY0.gt.j) then
                        q_sfcflx_y(I,J) = q_sfcflx_y(I,J) + qqsfc * &
                            (1.0 - 0.5 * (ABS(i-IXX0)))
                    elseif (JYY0.lt.j) then
                        q_sfcflx_y(I,J) = q_sfcflx_y(I,J) - 1.0 * &
                            qqsfc * (1.0 - 0.5 * (ABS(i-IXX0)))
                    else
                        q_sfcflx_y(I,J) = q_sfcflx_y(I,J) + 0.
                    end if

                    !DJG put adjustment in for (h) due to qqsfc

                    !yw changed as following:
                    tmp_adjust=qqsfc*1000

                    if((h(i,j) - tmp_adjust) <0 )  then
#ifdef HYDRO_D
                        print*, "Error Warning: surface head is negative:  ",i,j,ixx0,jyy0, &
                            h(i,j) - tmp_adjust
#endif
                        tmp_adjust = h(i,j)
                    end if
                    DH(i,j) = DH(i,j)-tmp_adjust
                    !$omp atomic update
                    DH_tmp(ixx0,jyy0) = DH_tmp(ixx0,jyy0) + tmp_adjust
                    !yw end change

                    !DG Boundary adjustments here
                    !DG Constant Flux Condition
#ifdef MPP_LAND
                    if( ((ixx0.eq.XX).and.(my_right_id .lt. 0)) .or. &
                            ((ixx0.eq.1) .and.(my_left_id  .lt. 0)) .or. &
                            ((jyy0.eq.1) .and.(my_down_id  .lt. 0)) .or. &
                            ((JYY0.eq.YY).and.(my_up_id    .lt. 0)) ) then
                        !QBDRY_tmp(IXX0,JYY0)=QBDRY_tmp(IXX0,JYY0) - qqsfc*1000.
#else
                        if ((ixx0.eq.XX).or.(ixx0.eq.1).or.(jyy0.eq.1)   &
                                .or.(JYY0.eq.YY )) then
                            !QBDRY(IXX0,JYY0)=QBDRY(IXX0,JYY0) - qqsfc*1000.
#endif
                            !$omp atomic update
                            QBDRY_tmp(IXX0,JYY0)=QBDRY_tmp(IXX0,JYY0) - qqsfc*1000.
                            if (gpu_ok) then
                                !$omp atomic update
                                ogc_qbdryt(1) = ogc_qbdryt(1) - qqsfc
                            else
                                QBDRYT = QBDRYT - qqsfc
                            endif
                            !$omp atomic update
                            DH_tmp(IXX0,JYY0)= DH_tmp(IXX0,JYY0)-tmp_adjust

                        end if
                    end if

                    !! End loop to route sfc water
                end if

        end do
    end do

#ifdef MPP_LAND
    if (multi_proc) then
        !$omp target update from(DH_tmp,QBDRY_tmp)
        call MPP_LAND_COM_REAL8(DH_tmp,XX,YY,1)
        call MPP_LAND_COM_REAL8(QBDRY_tmp,XX,YY,1)
        !$omp target update to(DH_tmp,QBDRY_tmp)
    endif
#endif

    if (.not. multi_proc) then
        ! np=1: only touch cells that actually received or lost water.
        !$omp target teams distribute parallel do collapse(2) private(dh_new) if(gpu_ok)
        do j=1,YY
            do i=1,XX
                if (DH(i,j) /= 0.d0 .or. DH_tmp(i,j) /= 0.d0 .or. &
                    QBDRY_tmp(i,j) /= 0.d0) then
                    dh_new = DH(i,j) + DH_tmp(i,j)
                    if (QBDRY_tmp(i,j) /= 0.d0) &
                        QBDRY(i,j) = QBDRY(i,j) + QBDRY_tmp(i,j)
                    H(i,j) = H(i,j) + dh_new
                    DH(i,j) = 0.d0
                    DH_tmp(i,j) = 0.d0
                    QBDRY_tmp(i,j) = 0.d0
                endif
            enddo
        enddo
    else
        !$omp target teams distribute parallel do collapse(2) if(gpu_ok)
        do j=1,YY
            do i=1,XX
                QBDRY(i,j) = QBDRY(i,j) + QBDRY_tmp(i,j)
                DH(i,j) = DH(i,j) + DH_tmp(i,j)
            enddo
        enddo

#ifdef MPP_LAND
        !$omp target update from(DH,QBDRY)
        call MPP_LAND_COM_REAL8(DH,XX,YY,99)
        call MPP_LAND_COM_REAL(QBDRY,XX,YY,99)
        !$omp target update to(DH,QBDRY)
#endif

        !$omp target teams distribute parallel do collapse(2) if(gpu_ok)
        do j=1,YY
            do i=1,XX
                H(i,j) = H(i,j) + DH(i,j)
                DH(i,j) = 0.d0
                DH_tmp(i,j) = 0.d0
                QBDRY_tmp(i,j) = 0.d0
            enddo
        enddo
    endif

!!! Scrape the outermost edges
    nedge = 2*XX + 2*(YY-2)

    if (.not. multi_proc) then
        ! np=1: directly adjust only the four boundary strips, one kernel.
        !$omp target teams distribute parallel do private(i,j,adj) if(gpu_ok)
        do k=1,nedge
            if (k .le. XX) then
                i = k
                j = 1
            elseif (k .le. 2*XX) then
                i = k - XX
                j = YY
            elseif (k .le. 2*XX + (YY-2)) then
                i = 1
                j = k - 2*XX + 1
            else
                i = XX
                j = k - 2*XX - (YY-2) + 1
            endif
            if (H(i,j) .gt. retent_dep(i,j)) then
                adj = H(i,j) - retent_dep(i,j)
                QBDRY(i,j) = QBDRY(i,j) - adj
                H(i,j) = H(i,j) - adj
            endif
        enddo
    else
        ! np>1: keep edge_adjust + halo exchange, touch only the boundary strips.
        !$omp target teams distribute parallel do private(i,j,adj) if(gpu_ok)
        do k=1,nedge
            if (k .le. XX) then
                i = k
                j = 1
            elseif (k .le. 2*XX) then
                i = k - XX
                j = YY
            elseif (k .le. 2*XX + (YY-2)) then
                i = 1
                j = k - 2*XX + 1
            else
                i = XX
                j = k - 2*XX - (YY-2) + 1
            endif
            edge_adjust(i,j) = 0.0
            if (H(i,j) .gt. retent_dep(i,j)) then
                edge_adjust(i,j) = H(i,j) - retent_dep(i,j)
            endif
        enddo

#ifdef MPP_LAND
        !$omp target update from(edge_adjust)
        call MPP_LAND_COM_REAL(edge_adjust,XX,YY,99)
        !$omp target update to(edge_adjust)
#endif

        !$omp target teams distribute parallel do private(i,j,adj) if(gpu_ok)
        do k=1,nedge
            if (k .le. XX) then
                i = k
                j = 1
            elseif (k .le. 2*XX) then
                i = k - XX
                j = YY
            elseif (k .le. 2*XX + (YY-2)) then
                i = 1
                j = k - 2*XX + 1
            else
                i = XX
                j = k - 2*XX - (YY-2) + 1
            endif
            adj = edge_adjust(i,j)
            QBDRY(i,j) = QBDRY(i,j) - adj
            H(i,j) = H(i,j) - adj
            edge_adjust(i,j) = 0.0
        enddo
    endif

!!! End outermost edge scrape

    return

    !DJG ----------------------------------------------------------------------
end subroutine ROUTE_OVERLAND1

!DJG ----------------------------------------------------------------------

!DJG     SUBROUTINE ROUTE_OVERLAND2
!DJG ----------------------------------------------------------------

SUBROUTINE ROUTE_OVERLAND2 (dt,                               &
        &          dist,h,qsfc,sox,soy,                                   &
        &          retent_dep,dist_rough,XX,YY,QBDRY,QBDRYT,               &
        &          q_sfcflx_x,q_sfcflx_y)

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    !
    !  Subroutine to route excess rainfall over the watershed
    !     using a 2d diffusion routing scheme.
    !
    !  Called from: main.f
    !
    !      Will try to formulate this to be called from NOAH
    !
    !  Returns: qsfc=DQOV   which in turn becomes DH in head calc.
    !
    !  Created:  Adaptded from CASC2D source code
    !  NOTE: dh from original code has been replaced by qsfc
    !        dhh replaced by qqsfc
    !
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
#ifdef MPP_LAND
    use module_mpp_land, only: left_id,down_id,right_id,&
        up_id,mpp_land_com_real,MPP_LAND_UB_COM, &
        MPP_LAND_LR_COM,mpp_land_com_integer
#endif

    IMPLICIT NONE


    !! Declare Passed variables

    real :: gsize
    INTEGER, INTENT(IN) :: XX,YY
    REAL, INTENT(IN) :: dt , dist(XX,YY,9)

    !! Declare passed arrays

    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: h
    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: qsfc
    REAL, INTENT(IN), DIMENSION(XX,YY) :: sox
    REAL, INTENT(IN), DIMENSION(XX,YY) :: soy
    REAL, INTENT(IN), DIMENSION(XX,YY) :: retent_dep
    REAL, INTENT(IN), DIMENSION(XX,YY) :: dist_rough
    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: QBDRY
    REAL, INTENT(INOUT), DIMENSION(XX,YY) :: q_sfcflx_x,q_sfcflx_y
    REAL, INTENT(INOUT) :: QBDRYT
    REAL  :: DH(XX,YY)

    !!! Declare Local Variables

    REAL :: dhdx,dhdy,alfax,alfay
    REAL :: hh53,qqsfc,hh,dt_new
    REAL :: sfx,sfy
    REAL :: tmp_adjust

    INTEGER :: i,j

    !!! Initialize variables




    !!! Begin Routing of Excess Rainfall over the Watershed


    DH = 0
    !!! Loop to route water in x-direction
    do j=1,YY
        do i=1,XX
            ! check for boundary gridpoint?
            if (i.eq.XX) GOTO 998
            gsize = dist(i,j,3)

            ! check for detention storage?
            if (h(i,j).lt.retent_dep(i,j).AND.     &
                h(i+1,j).lt.retent_dep(i+1,j)) GOTO 998

            dhdx = (h(i+1,j)/1000. - h(i,j)/1000.) / gsize  ! gisze-(m),h-(mm)

            sfx = (sox(i,j)-dhdx+1E-30)
            if (abs(sfx).lt.1E-20) sfx=1E-20
            alfax = ((abs(sfx))**0.5)/dist_rough(i,j)
            if (sfx.lt.0.) then
                hh=(h(i+1,j)-retent_dep(i+1,j))/1000.
            else
                hh=(h(i,j)-retent_dep(i,j))/1000.
            end if

            if ((retent_dep(i,j).gt.0.).AND.(hh.le.0.)) GOTO 998
            if (hh.lt.0.) then
                GOTO 998
            end if

            hh53=hh**(5./3.)

            ! Calculate q-flux... (units (m))
            qqsfc = (sfx/abs(sfx))*alfax*hh53*dt/gsize
            q_sfcflx_x(I,J) = q_sfcflx_x(I,J) + qqsfc

            !DJG put adjustment in for (h) due to qqsfc

            !yw changed as following:
            tmp_adjust=qqsfc*1000
            if(tmp_adjust .le. 0 ) GOTO 998
            if((h(i,j) - tmp_adjust) <0 )  then
#ifdef HYDRO_D
                print*, "WARNING: surface head is negative:  ",i,j
#endif
                tmp_adjust = h(i,j)
            end if
            if((h(i+1,j) + tmp_adjust) <0) then
#ifdef HYDRO_D
                print*, "WARNING: surface head is negative: ",i+1,j
#endif
                tmp_adjust = -1*h(i+1,j)
            end if
            Dh(i,j) = Dh(i,j)-tmp_adjust
            Dh(i+1,j) = Dh(i+1,j) + tmp_adjust
            !yw end change



            !DG Boundary adjustments here
            !DG Constant Flux Condition
#ifdef MPP_LAND
            if ((i.eq.1).AND.(sfx.lt.0).and. &
                    (left_id .lt. 0) ) then
#else
                if ((i.eq.1).AND.(sfx.lt.0)) then
#endif
                    Dh(i,j) = Dh(i,j) + qqsfc*1000.
                    QBDRY(I,J)=QBDRY(I,J) + qqsfc*1000.
                    QBDRYT=QBDRYT + qqsfc*1000.
#ifdef MPP_LAND
                else if ( (i.eq.(XX-1)).AND.(sfx.gt.0) &
                        .and. (right_id .lt. 0) ) then
#else
                else if ((i.eq.(XX-1)).AND.(sfx.gt.0)) then
#endif
                    tmp_adjust = qqsfc*1000.
                    if(h(i+1,j).lt.tmp_adjust) tmp_adjust = h(i+1,j)
                    Dh(i+1,j) = Dh(i+1,j) - tmp_adjust
                    !DJG Re-assign h(i+1) = 0.0 when <0.0 (from rounding/truncation error)
                    QBDRY(I+1,J)=QBDRY(I+1,J) - tmp_adjust
                    QBDRYT=QBDRYT - tmp_adjust
                end if


                998     continue

                !! End loop to route sfc water in x-direction
        end do
    end do

    H = H + DH
#ifdef MPP_LAND
    call MPP_LAND_LR_COM(H,XX,YY,99)
    call MPP_LAND_LR_COM(QBDRY,XX,YY,99)
#endif


    DH = 0
    !!!! Loop to route water in y-direction
    do j=1,YY
        do i=1,XX

            !! check for boundary grid point?
            if (j.eq.YY) GOTO 999
            gsize = dist(i,j,1)


            !! check for detention storage?
            if (h(i,j).lt.retent_dep(i,j).AND.     &
                h(i,j+1).lt.retent_dep(i,j+1)) GOTO 999

            dhdy = (h(i,j+1)/1000. - h(i,j)/1000.) / gsize

            sfy = (soy(i,j)-dhdy+1E-30)
            if (abs(sfy).lt.1E-20) sfy=1E-20
            alfay = ((abs(sfy))**0.5)/dist_rough(i,j)
            if (sfy.lt.0.) then
                hh=(h(i,j+1)-retent_dep(i,j+1))/1000.
            else
                hh=(h(i,j)-retent_dep(i,j))/1000.
            end if

            if ((retent_dep(i,j).gt.0.).AND.(hh.le.0.)) GOTO 999
            if (hh.lt.0.) then
                GOTO 999
            end if

            hh53=hh**(5./3.)

            ! Calculate q-flux...
            qqsfc = (sfy/abs(sfy))*alfay*hh53*dt / gsize
            q_sfcflx_y(I,J) = q_sfcflx_y(I,J) + qqsfc


            !DJG put adjustment in for (h) due to qqsfc
            !yw	  h(i,j) = h(i,j)-qqsfc*1000.
            !yw          h(i,j+1) = h(i,j+1) + qqsfc*1000.
            !yw changed as following:
            tmp_adjust=qqsfc*1000
            if(tmp_adjust .le. 0 ) GOTO 999

            if((h(i,j) - tmp_adjust) <0 )  then
#ifdef HYDRO_D
                print *, "WARNING: surface head is negative:  ",i,j
#endif
                tmp_adjust = h(i,j)
            end if
            if((h(i,j+1) + tmp_adjust) <0) then
#ifdef HYDRO_D
                print *, "WARNING: surface head is negative: ",i,j+1
#endif
                tmp_adjust = -1*h(i,j+1)
            end if
            Dh(i,j) = Dh(i,j)-tmp_adjust
            Dh(i,j+1) = Dh(i,j+1) + tmp_adjust
            !yw end change

            !qsfc(i,j) = qsfc(i,j)-qqsfc
            !qsfc(i,j+1) = qsfc(i,j+1) + qqsfc
            !!DG Boundary adjustments here
            !!DG Constant Flux Condition
#ifdef MPP_LAND
            if ((j.eq.1).AND.(sfy.lt.0)   &
                    .and. (down_id .lt. 0) ) then
#else
                if ((j.eq.1).AND.(sfy.lt.0)) then
#endif
                    Dh(i,j) = Dh(i,j) + qqsfc*1000.
                    QBDRY(I,J)=QBDRY(I,J) + qqsfc*1000.
                    QBDRYT=QBDRYT + qqsfc*1000.
#ifdef MPP_LAND
                else if ((j.eq.(YY-1)).AND.(sfy.gt.0) &
                        .and. (up_id .lt. 0) ) then
#else
                else if ((j.eq.(YY-1)).AND.(sfy.gt.0)) then
#endif
                    tmp_adjust = qqsfc*1000.
                    if(h(i,j+1).lt.tmp_adjust) tmp_adjust = h(i,j+1)
                    Dh(i,j+1) = Dh(i,j+1) - tmp_adjust
                    !DJG Re-assign h(j+1) = 0.0 when <0.0 (from rounding/truncation error)
                    QBDRY(I,J+1)=QBDRY(I,J+1) - tmp_adjust
                    QBDRYT=QBDRYT - tmp_adjust
                end if

                999     continue

                !!!! End loop to route sfc water in y-direction
        end do
    end do

    H = H +DH
#ifdef MPP_LAND
    call MPP_LAND_UB_COM(H,XX,YY,99)
    call MPP_LAND_UB_COM(QBDRY,XX,YY,99)
#endif
    return

    !DJG ----------------------------------------------------------------------
end subroutine ROUTE_OVERLAND2
