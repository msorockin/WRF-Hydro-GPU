!-----------------------------------------------------------------------
! Persistent device-side state shared by the routing GPU blocks.
! Static fields and fine-grid state are mapped once and then updated
! explicitly only where the host actually needs them.
!-----------------------------------------------------------------------
module routing_gpu_persistent
   implicit none
   logical, save :: rg_disagg_mapped = .false.
   logical, save :: rg_findzwat_mapped = .false.
   logical, save :: rg_sub_mapped = .false.
   logical, save :: rg_agg_mapped = .false.
   logical, save :: rg_infx_resident = .false.
   real(8), allocatable, save :: rg_qsub_tmp(:,:), rg_qsubdry_tmp(:,:)
   real(8), allocatable, save :: rg_qsubdryt_dev(:)
   real, allocatable, save :: rg_cwatavail(:,:)
   integer, allocatable, save :: rg_satlyrchk(:,:)
end module routing_gpu_persistent
