!-----------------------------------------------------------------------
! Per-column body of NOAHMPLSM.  This file is textually included twice:
!   1) in the OpenMP target GPU loop (NOAHMP_GPU_BODY defined), where
!      glacier and crocus code paths are excluded because the GPU branch
!      is only taken for crocus_opt == 0 and domains without ISICE_TABLE;
!   2) in the host CPU fallback loop (NOAHMP_GPU_BODY undefined).
! The CYCLE/ELSE structure of the original loop is rewritten as
! ELSE IF so that the body is legal inside a collapsed target loop.
!-----------------------------------------------------------------------
      ! Reset GLACR and ICE at the start of every iteration
#ifndef NOAHMP_GPU_BODY
      GLACR = 0
#endif
      ICE   = 0

    IF (XICE(I,J) >= XICE_THRES) THEN
       ICE = 1                            ! Sea-ice point

       SH2O  (i,1:NSOIL,j) = 1.0
       XLAIXY(i,j)         = 0.01

    ELSE IF ((XLAND(I,J)-1.5) < 0.) THEN

!     2D to 1D

! IN only

       COSZ   = COSZIN  (I,J)                         ! cos zenith angle []
       LAT    = XLATIN  (I,J)                         ! latitude [rad]
       Z_ML   = 0.5*DZ8W(I,1,J)                       ! DZ8W: thickness of full levels; ZLVL forcing height [m]
       VEGTYP = IVGTYP(I,J)                           ! vegetation type
       SOILTYP= ISLTYP(I,J)                           ! soil type
       FVEG   = VEGFRA(I,J)/100.                      ! vegetation fraction [0-1]
       FVGMAX = VEGMAX (I,J)/100.                     ! Vegetation fraction annual max [0-1]
       TBOT = TMN(I,J)                                ! Fixed deep soil temperature for land
       T_ML   = T3D(I,1,J)                            ! temperature defined at intermediate level [K]
       Q_ML   = QV3D(I,1,J)/(1.0+QV3D(I,1,J))         ! convert from mixing ratio to specific humidity [kg/kg]
       U_ML   = U_PHY(I,1,J)                          ! u-wind at interface [m/s]
       V_ML   = V_PHY(I,1,J)                          ! v-wind at interface [m/s]
       SWDN   = SWDOWN(I,J)                           ! shortwave down from SW scheme [W/m2]
       LWDN   = GLW(I,J)                              ! total longwave down from LW scheme [W/m2]
       P_ML   =(P8W3D(I,KTS+1,J)+P8W3D(I,KTS,J))*0.5  ! surface pressure defined at intermediate level [Pa]
	                                              !    consistent with temperature, mixing ratio
       PSFC   = P8W3D(I,1,J)                          ! surface pressure defined a full levels [Pa]
       PRCP   = PRECIP_IN (I,J) / DT                  ! timestep total precip rate (glacier) [mm/s]! MB: v3.7

       CROPTYPE = 0
#ifndef NOAHMP_GPU_BODY
       if (crocus_opt /= 0) then
          ZFLOW_ICE = 0
          ZFLOW_SNOW = 0
       end if
#endif

       IF (PRESENT(MP_RAINC) .AND. PRESENT(MP_RAINNC) .AND. PRESENT(MP_SHCV) .AND. &
           PRESENT(MP_SNOW)  .AND. PRESENT(MP_GRAUP)  .AND. PRESENT(MP_HAIL)   ) THEN

         PRCPCONV  = MP_RAINC (I,J)/DT                ! timestep convective precip rate [mm/s]     ! MB: v3.7
         PRCPNONC  = MP_RAINNC(I,J)/DT                ! timestep non-convective precip rate [mm/s] ! MB: v3.7
         PRCPSHCV  = MP_SHCV(I,J)  /DT                ! timestep shallow conv precip rate [mm/s]   ! MB: v3.7
         PRCPSNOW  = MP_SNOW(I,J)  /DT                ! timestep snow precip rate [mm/s]           ! MB: v3.7
         PRCPGRPL  = MP_GRAUP(I,J) /DT                ! timestep graupel precip rate [mm/s]        ! MB: v3.7
         PRCPHAIL  = MP_HAIL(I,J)  /DT                ! timestep hail precip rate [mm/s]           ! MB: v3.7

         PRCPOTHR  = PRCP - PRCPCONV - PRCPNONC - PRCPSHCV ! take care of other (fog) contained in rainbl
	 PRCPOTHR  = MAX(0.0,PRCPOTHR)
	 PRCPNONC  = PRCPNONC + PRCPOTHR
         PRCPSNOW  = PRCPSNOW + SR(I,J)  * PRCPOTHR
       ELSE
         PRCPCONV  = 0.
         PRCPNONC  = PRCP
         PRCPSHCV  = 0.
         PRCPSNOW  = SR(I,J) * PRCP
         PRCPGRPL  = 0.
         PRCPHAIL  = 0.
       ENDIF

! IN/OUT fields

       ISNOW                 = ISNOWXY (I,J)                ! snow layers []
       SMC  (      1:NSOIL)  = SMOIS   (I,      1:NSOIL,J)  ! soil total moisture [m3/m3]
       SMH2O(      1:NSOIL)  = SH2O    (I,      1:NSOIL,J)  ! soil liquid moisture [m3/m3]
       STC  (-NSNOW+1:    0) = TSNOXY  (I,-NSNOW+1:    0,J) ! snow temperatures [K]
       STC  (      1:NSOIL)  = TSLB    (I,      1:NSOIL,J)  ! soil temperatures [K]
       SWE                   = SNOW    (I,J)                ! snow water equivalent [mm]
       SNDPTH                = SNOWH   (I,J)                ! snow depth [m]
       QSFC1D                = QSFC    (I,J)

! INOUT (with no Noah LSM equivalent)

       TV                    = TVXY    (I,J)                ! leaf temperature [K]
       TG                    = TGXY    (I,J)                ! ground temperature [K]
       CANLIQ                = CANLIQXY(I,J)                ! canopy liquid water [mm]
       CANICE                = CANICEXY(I,J)                ! canopy frozen water [mm]
       EAH                   = EAHXY   (I,J)                ! canopy vapor pressure [Pa]
       TAH                   = TAHXY   (I,J)                ! canopy temperature [K]
       CM                    = CMXY    (I,J)                ! avg. momentum exchange (MP only) [m/s]
       CH                    = CHXY    (I,J)                ! avg. heat exchange (MP only) [m/s]
       FWET                  = FWETXY  (I,J)                ! canopy fraction wet or snow
       SNEQVO                = SNEQVOXY(I,J)                ! SWE previous timestep
       ALBOLD                = ALBOLDXY(I,J)                ! albedo previous timestep, for snow aging
       QSNOW                 = QSNOWXY (I,J)                ! snow falling on ground
       QRAIN                 = QRAINXY (I,J)                ! rain falling on ground
       WSLAKE                = WSLAKEXY(I,J)                ! lake water storage (can be neg.) (mm)
       ZWT                   = ZWTXY   (I,J)                ! depth to water table [m]
       WA                    = WAXY    (I,J)                ! water storage in aquifer [mm]
       WT                    = WTXY    (I,J)                ! water in aquifer&saturated soil [mm]
       ZSNSO(-NSNOW+1:NSOIL) = ZSNSOXY (I,-NSNOW+1:NSOIL,J) ! depth to layer interface
       SNICE(-NSNOW+1:    0) = SNICEXY (I,-NSNOW+1:    0,J) ! snow layer ice content
       SNLIQ(-NSNOW+1:    0) = SNLIQXY (I,-NSNOW+1:    0,J) ! snow layer water content
       LFMASS                = LFMASSXY(I,J)                ! leaf mass
       RTMASS                = RTMASSXY(I,J)                ! root mass
       STMASS                = STMASSXY(I,J)                ! stem mass
       WOOD                  = WOODXY  (I,J)                ! mass of wood (incl. woody roots) [g/m2]
       STBLCP                = STBLCPXY(I,J)                ! stable carbon pool
       FASTCP                = FASTCPXY(I,J)                ! fast carbon pool
       PLAI                  = XLAIXY  (I,J)                ! leaf area index [-] (no snow effects)
       PSAI                  = XSAIXY  (I,J)                ! stem area index [-] (no snow effects)
       TAUSS                 = TAUSSXY (I,J)                ! non-dimensional snow age
       SMCEQ(       1:NSOIL) = SMOISEQ (I,       1:NSOIL,J)
       SMCWTD                = SMCWTDXY(I,J)
       RECH                  = 0.
       DEEPRECH              = 0.

       SLOPETYP     = 1                               ! set underground runoff slope term
       IST          = 1                               ! MP surface type: 1 = land; 2 = lake
       SOILCOLOR    = 4                               ! soil color: assuming a middle color category ?????????

       IF(SOILTYP == 14 .AND. XICE(I,J) == 0.) THEN
#ifndef NOAHMP_GPU_BODY
          IF(IPRINT) PRINT *, ' SOIL TYPE FOUND TO BE WATER AT A LAND-POINT'
          IF(IPRINT) PRINT *, i,j,'RESET SOIL in surfce.F'
#endif
          SOILTYP = 7
       ENDIF

#ifdef SPATIAL_SOIL
       parameters%bexp   = BEXP_3D  (I,1:NSOIL,J) ! C-H B exponent
       parameters%smcdry = SMCDRY_3D(I,1:NSOIL,J) ! Soil Moisture Limit: Dry
       parameters%smcwlt = SMCWLT_3D(I,1:NSOIL,J) ! Soil Moisture Limit: Wilt
       parameters%smcref = SMCREF_3D(I,1:NSOIL,J) ! Soil Moisture Limit: Reference
       parameters%smcmax = SMCMAX_3D(I,1:NSOIL,J) ! Soil Moisture Limit: Max
       parameters%dksat  = DKSAT_3D (I,1:NSOIL,J) ! Saturated Soil Conductivity
       parameters%dwsat  = DWSAT_3D (I,1:NSOIL,J) ! Saturated Soil Diffusivity
       parameters%psisat = PSISAT_3D(I,1:NSOIL,J) ! Saturated Matric Potential
       parameters%quartz = QUARTZ_3D(I,1:NSOIL,J) ! Soil quartz content
       parameters%refdk  = REFDK_2D (I,J)         ! Reference Soil Conductivity
       parameters%refkdt = REFKDT_2D(I,J)         ! Soil Infiltration Parameter
       parameters%slope  = SLOPE_2D (I,J)         ! Soil Drainage Parameter
       parameters%cwpvt  = CWPVT_2D(I,J)          ! Canopy wind parameter
       parameters%vcmx25 = VCMX25_2D(I,J)         ! VCmax at 25C
       parameters%mp     = MP_2D(I,J)             ! Slope of Ball-Berry rs-P relationship
       parameters%hvt    = HVT_2D(I,J)            ! Canopy Height
       parameters%mfsno  = MFSNO_2D(I,J)          ! Snow cover m parameter
       parameters%rsurf_exp = RSURFEXP_2D(I,J)    ! exponent in the shape parameter for soil resistance option 1
       parameters%axaj   = AXAJ_2D(I,J)           ! Xinanjiang: Tension water distribution inflection parameter [-]
       parameters%bxaj   = BXAJ_2D(I,J)           ! Xinanjiang: Tension water distribution shape parameter [-]
       parameters%xxaj   = XXAJ_2D(I,J)           ! Xinanjiang: Free water distribution shape parameter [-]
       parameters%imperv = IMPERV_2D(I,J)         ! impervious fraction
       parameters%ssi    = SSI_2D(I,J)            ! liquid water holding capacity for snowpack (m3/m3)
       parameters%snow_ret_fac = SNOWRETFAC_2D(I,J)   ! snowpack water release timescale factor (1/s)
       parameters%tau0   = TAU0_2D(I,J)           ! tau0 from Yang97 eqn. 10a
       parameters%rsurf_snow = RSURFSNOW_2D(I,J)  ! surface resistence for snow [s/m]
       parameters%scamax = SCAMAX_2D(I,J)         ! maximum fractional snow covered area (0.0-1.0)
#endif
       CALL TRANSFER_MP_PARAMETERS(VEGTYP,SOILTYP,SLOPETYP,SOILCOLOR,CROPTYPE,parameters,iopt_imperv)

       GRAIN = 0.0                ! mass of grain [g/m2]
       GDD   = 0.0                ! growing degree days
       PGS   = 0                  ! crop growth stage

       if (HVT_TABLE(VEGTYP) > 0.0) then
         parameters%hvb = parameters%hvt * HVB_TABLE(VEGTYP) / HVT_TABLE(VEGTYP)
       else
         parameters%hvb = 0.0
       endif

       !ADCHANGE: Add some sanity checks in case calibration knocks the order of these out of sequence.
       !The min diffs were pulled from the existing SOILPARM.TBL defaults.
       !Currently water is 0, so enforcing 0 as the absolute min.
       parameters%smcmax = min(parameters%smcmax, 1.0)
       parameters%smcref = max(min(parameters%smcref, parameters%smcmax - 0.01), 0.0)
       parameters%smcwlt = max(min(parameters%smcwlt, parameters%smcref - 0.01), 0.0)
       parameters%smcdry = max(min(parameters%smcdry, parameters%smcref - 0.01), 0.0)

! Initialized local

       FICEOLD = 0.0
       FICEOLD(ISNOW+1:0) = SNICEXY(I,ISNOW+1:0,J) &  ! snow ice fraction
           /(SNICEXY(I,ISNOW+1:0,J)+SNLIQXY(I,ISNOW+1:0,J))
       CO2PP  = CO2_TABLE * P_ML                      ! partial pressure co2 [Pa]
       O2PP   = O2_TABLE  * P_ML                      ! partial pressure  o2 [Pa]
       FOLN   = 1.0                                   ! for now, set to nitrogen saturation
       QC     = undefined_value                       ! test dummy value
       PBLH   = undefined_value                       ! test dummy value ! PBL height
       DZ8W1D = DZ8W (I,1,J)                          ! thickness of atmospheric layers

#ifndef NOAHMP_GPU_BODY
! Initialize crocus, !  Do this before NOAHMP, so that outputs (such as TG) from Noah-mp glacier affect Crocus this step
       if (crocus_opt /= 0) then
          GLACINFOH = GLACINFO(I,J)   ! vegetation type

          ZP_SNOWSWE(1,1:act_level) = PSNOWSWEXY(I,1:act_level,J)
          ZP_SNOWRHO(1,1:act_level) = PSNOWRHOXY(I,1:act_level,J)
          ZP_SNOWHEAT(1,1:act_level) = PSNOWHEATXY(I,1:act_level,J)
          ZP_SNOWGRAN1(1,1:act_level) = PSNOWGRAN1XY(I,1:act_level,J)
          ZP_SNOWGRAN2(1,1:act_level) = PSNOWGRAN2XY(I,1:act_level,J)
          ZP_SNOWHIST(1,1:act_level) = PSNOWHISTXY(I,1:act_level,J)
          ZP_SNOWAGE(1,1:act_level)= PSNOWAGEXY(I,1:act_level,J)
          ZP_SNOWLIQ(1,1:act_level) = PSNOWLIQXY(I,1:act_level,J)
          ZP_SNOWTEMP(1,1:act_level) = PSNOWTEMPXY(I,1:act_level,J)
          ZP_SNOWDZ(1,1:act_level) = PSNOWDZXY(I,1:act_level,J)
          ZP_SNOWALB(1) =  PSNOWALBXY(I,J)
          ZP_EVAP(1)    =  0 !PSNOWEVAPXY(I,J)
          ZP_vis_icealb(1) = VIS_ICEALB(I,J)

          ZP_ZENITH    = ACOS(COSZIN(I,J))

          ! Currently the surfex naming convention is being used
          ZP_PS(1)  =   PSFC
          ZP_SRSNOW(1) = QSNOW
          ZP_TA(1) = T_ML
          ZP_TG(1)  =  TSLB(i,1,j)
          IF (ZP_SNOWTEMP(1,3) .ne. 0 ) then
             ZP_TG(1)  =  (TSLB(i,1,j)+ZP_SNOWTEMP(1,3))/2.
          end if
          ZP_RHOA(1) = P_ML/(T_ML*287.058)
          ZP_SW_RAD(1)  = SWDN
          ZP_LW_RAD(1)  = LWDN
          ZP_ZREF(1)       = Z_ML
          ZP_HSNOW(1)   = FSH
          ZP_LES3L(1)      = FGEV
          ZP_EVAP(1)       = ESOIL
          ZP_EMISNOW(1) = EMISSI
          ZP_CDSNOW(1)  = CM
          ZP_CHSNOW(1)  = CH
          ZP_QS(1)             = QSFC1D
          ZP_QA(1)             =Q_ML
          ZP_ALB(1)            = ALBEDO(I,J) !soil/vegetation albedo. Is SALB combined snow/soil albedo?
          ZP_EXNA(1)             = (P_ML/1.e5)** (287.04/1004.6) !(P/XP00)**(XRD/XCPD)
          ZP_EXNS(1)             = (PSFC/1.e5)** (287.04/1004.6) !(P/XP00)**(XRD/XCPD)
          ZP_DIRCOSZW(1)   = 1.0    !(for now we use a flat surface)
          ZP_UREF(1)            = Z_ML

          ZP_Z0EFF(1)          =  XZ0SN
          ZP_Z0NAT(1)         =  XZ0SN
          ZP_Z0HNAT(1)      = XZ0HSN

          !     in offline mode, A_COEF = 0, and B_COEF = variable of interest at atmospheric level  (Boone et al, 2017; The interaction between soil-biasphere-------)
          ZP_PSN3L(1)    = 1.0
          ZP_VMOD(1)     = 1.0      !(assume terrain is flat)
          ZP_D_G(1)         = 0.1   ! should read from namelits (soil_thick_input)

          !     Fluxes
          ZP_FSA_CROCUS(1)  = 0
          ZP_FSR_CROCUS(1) = 0
          ZP_FIRA_CROCUS(1) = 0

          ZP_SOILCOND(1) = 0.32333+(0.10073*(-ZSNSO(1)))

          ZP_PEW_A_COEF(1)  = 0.0
          ZP_PEW_B_COEF(1)  = sqrt(U_ML**2+V_ML**2)
          ZP_PET_A_COEF(1)    =0.0
          ZP_PEQ_A_COEF(1)   = 0.0
          ZP_PET_B_COEF(1)   = T_ML*(1.e5/P_ML)** (287.04/1004.6)
          ZP_PEQ_B_COEF(1)   = Q_ML

          ZP_VMOD(1)  =      ZP_PEW_B_COEF(1)


          ! Added from module_sf_noahmp_glacier:
          ! partition precipitation into rain and snow (from CANWATER)
          ! Jordan (1991)
          IF(IOPT_SNF == 1 .OR. IOPT_SNF == 4) THEN
             IF(T_ML > ZTFRZ+2.5)THEN
                ZFPICE = 0.
             ELSE
                IF(T_ML <= ZTFRZ+0.5)THEN
                   ZFPICE = 1.0
                ELSE IF(T_ML <= ZTFRZ+2.)THEN
                   ZFPICE = 1.-(-54.632 + 0.2*T_ML)
                ELSE
                   ZFPICE = 0.6
                ENDIF
             ENDIF
          ENDIF

          IF(IOPT_SNF == 2) THEN
             IF(T_ML >= ZTFRZ+2.2) THEN
                ZFPICE = 0.
             ELSE
                ZFPICE = 1.0
             ENDIF
          ENDIF

          IF(IOPT_SNF == 3) THEN
             IF(T_ML >= ZTFRZ) THEN
                ZFPICE = 0.
             ELSE
                ZFPICE = 1.0
             ENDIF
          ENDIF

          !     Hedstrom NR and JW Pomeroy (1998), Hydrol. Processes, 12, 1611-1625
          !     fresh snow density

          ZP_RRSNOW(1)   = PRCP* (1.-ZFPICE)
          ZP_SRSNOW(1)   = PRCP*ZFPICE

          ZP_THRUFAL(:) = 0.0
      end if ! crocus_opt /= 0
#endif

       IF(VEGTYP == 25) FVEG = 0.0                  ! Set playa, lava, sand to bare
       IF(VEGTYP == 25) PLAI = 0.0
       IF(VEGTYP == 26) FVEG = 0.0                  ! hard coded for USGS
       IF(VEGTYP == 26) PLAI = 0.0
       IF(VEGTYP == 27) FVEG = 0.0
       IF(VEGTYP == 27) PLAI = 0.0

#ifndef NOAHMP_GPU_BODY
       ! If running crocus, test if glaicer has has comletely melted, then RUN NoahMP
       IF ( (crocus_opt == 0) .or. (GLACINFOH == 1 .and. ZP_SNOWDZ(1,1) .eq. 0.0)) THEN
          IF ( VEGTYP == ISICE_TABLE ) THEN
             ICE = -1                           ! Land-ice point
             if (crocus_opt /= 0) &
                  GLACR = 1
             CALL NOAHMP_OPTIONS_GLACIER(IOPT_ALB  ,IOPT_SNF  ,IOPT_TBOT, IOPT_STC, IOPT_GLA )

             TBOT = MIN(TBOT,263.15)                      ! set deep temp to at most -10C
             CALL NOAHMP_GLACIER(I,       J,    COSZ,   NSNOW,   NSOIL,      DT, & ! IN : Time/Space/Model-related
                              T_ML,    P_ML,    U_ML,    V_ML,    Q_ML,    SWDN, & ! IN : Forcing
                              PRCP,    LWDN,    TBOT,    Z_ML, FICEOLD,   ZSOIL, & ! IN : Forcing
                              parameters%swe_limit,                              & ! IN : Forcing
                             QSNOW, QRAIN, SNEQVO,  ALBOLD,   CM,   CH,   ISNOW, & ! IN/OUT :
                               SWE,     SMC,   ZSNSO,  SNDPTH,   SNICE,   SNLIQ, & ! IN/OUT :
                                TG,     STC,   SMH2O,   TAUSS,  QSFC1D,          & ! IN/OUT :
                               FSA,     FSR,    FIRA,     FSH,    FGEV,   SSOIL, & ! OUT :
                              TRAD,   ESOIL,   RUNSF,   RUNSB,     SAG,    SALB, & ! OUT :
                             QSNBOT,PONDING,PONDING1,PONDING2,    T2MB,    Q2MB, & ! OUT :
                             EMISSI,  FPICE,    CHB2 &                             ! OUT :
#ifdef WRF_HYDRO
                             , sfcheadrt(i,j)                                      &
#endif
                             )
          ENDIF ! VEGTYP == ISICE_TABLE
       ELSE IF (crocus_opt /= 0 .and. GLACINFOH == 1 .and. ZP_SNOWDZ(1,1) .gt. 0.0) THEN
          ICE = -1               ! Land-ice point
          GLACR= 1
          CALL NOAHMP_OPTIONS_GLACIER(IOPT_ALB  ,IOPT_SNF  ,IOPT_TBOT, IOPT_STC, IOPT_GLA )
          TBOT = MIN(TBOT,263.15) ! set deep temp to at most -10C
                                  ! send snow info from crocus to Noahmp_glacier to calc 2m temps etc
                                  ! move NOAHMP_GLACIER to after CROCUS
                                  ! for temperatre glacier, set top soil temp to 272
          ZP_TG(1) = 272.0
          ! Why is this if block here? Not sure top condition would ever trigger  
          ! given we are already in an if block requiring ZP_SNOWDZ(1,1) .gt. 0.0. (AD)
          IF (ZP_SNOWDZ(1,1) .eq. 0.0 .and. ZP_SRSNOW(1) .eq. 0.0) THEN
          ELSE
            CALL SNOWCRO(HSNOWRES, OGLACIER, HIMPLICIT_WIND,                   & !(IN)
                  ZP_PEW_A_COEF, ZP_PEW_B_COEF,                                & !(IN)
                  ZP_PET_A_COEF, ZP_PEQ_A_COEF, ZP_PET_B_COEF, ZP_PEQ_B_COEF,  & !(IN)
                  ZP_SNOWSWE,ZP_SNOWRHO, ZP_SNOWHEAT, ZP_SNOWALB,              & ! (INOUT) !several layers
                  ZP_SNOWGRAN1, ZP_SNOWGRAN2, ZP_SNOWHIST, ZP_SNOWAGE, DT,     & !(INOUT) PTSTEP: (IN)
                  ZP_PS, ZP_SRSNOW, ZP_RRSNOW ,ZP_PSN3L, ZP_TA, ZP_TG,         & !(IN)
                  ZP_SW_RAD, ZP_QA, ZP_VMOD, ZP_LW_RAD, ZP_RHOA, ZP_UREF,      & !(IN)
                  ZP_EXNS, ZP_EXNA, ZP_DIRCOSZW, ZP_ZREF, ZP_Z0NAT, ZP_Z0EFF,  & !(IN)
                  ZP_Z0HNAT, ZP_ALB, ZP_SOILCOND, ZP_D_G,                      & !(IN)
                  ZP_SNOWLIQ,                                                  & !(OUT)
                  ZP_SNOWTEMP, ZP_SNOWDZ, ZP_THRUFAL, ZP_GRNDFLUX, ZP_EVAPCOR, & !(OUT)
                  ZP_RNSNOW, ZP_HSNOW, ZP_GFLUXSNOW, ZP_HPSNOW, ZP_LES3L,      & !(OUT)
                  ZP_LEL3L, ZP_EVAP, ZP_SNDRIFT, ZP_RI,                        & !(OUT)
                  ZP_EMISNOW, ZP_CDSNOW, ZP_USTARSNOW,                         & !(OUT)
                  ZP_CHSNOW, ZP_SNOWHMASS, ZP_QS,                              & !(OUT)
                  ZP_VEGTYPE, ZP_ZENITH,                                       & !(IN)
                  OSNOWDRIFT,OSNOWDRIFT_SUBLIM,                                & !(IN)
                  OSNOW_ABS_ZENITH, HSNOWMETAMO,HSNOWRAD,                      &
                  act_level, ZP_VIS_ICEALB,                                    &
                  ZP_FSA_CROCUS, ZP_FSR_CROCUS, ZP_FIRA_CROCUS,                &
                  ZFLOW_ICE, ZFLOW_SNOW,                                       &
                  I,J) !(OUT)

             !  Call to NOAHM_GLACIER to after CROCUS to calculte 2m temp and other 2m variables.
             !  But use snow info from CROCUS.

             ZSNSO(-NSNOW:0) = 0.0
             ALBOLD= ZP_SNOWALB(1)
             SNDPTHH = sum(ZP_SNOWDZ)
             SNEQVOH= sum(PSNOWSWEXY(I,:,J))
             SWEH = sum(ZP_SNOWDZ) ! duplicate of SNDPTHH?
             ZSNSOTH(-1)=-SNDPTHH/2
             zsnsoTH(0)=-SNDPTHH
             ZSNSOTH(1)=-SNDPTHH-0.1
             zSNSOTH(2)=ZSNSO(1)-0.3
             zSNSOTH(3)=ZSNSO(2)-0.6
             zSNSOTH(4)=ZSNSO(3)-1.0
             STC(-NSNOW+3)=273.15
             STC(-NSNOW+2)=(ZP_SNOWTEMP(1,1))
             ISNOW=-NSNOW+1 ! (for glacier, always assume a snow layer)
             SNICEH=sum(PSNOWDZXY(I,:,J))*1000./(NSNOW)
             if (SNDPTHH .eq. 0) then
                if(VEGTYP .eq. 24) then
                   ISNOW=1
                else
                   ISNOW=0
                endif
             endif

             CALL NOAHMP_GLACIER(     I,       J,    COSZ,   NSNOW,   NSOIL,      DT, & ! IN : Time/Space/Model-related
                  T_ML,    P_ML,    U_ML,    V_ML,    Q_ML,    SWDN,   & ! IN : Forcing
                  PRCP,    LWDN,    TBOT,    Z_ML, FICEOLD,   ZSOIL,   & ! IN : Forcing
                  parameters%swe_limit                               , & ! IN : Forcing
                  QSNOW, QRAIN, SNEQVOH,  ALBOLD,   CM,   CH,   ISNOW, & ! IN/OUT :
!                 SWE,     SMC,   ZSNSO,  SNDPTH,   SNICE,   SNLIQ,    & ! IN/OUT :
                  SWEH,     SMC,   ZSNSOTH,  SNDPTHH,   SNICEH,   SNLIQ, & ! IN/OUT :
                  TG,     STC,   SMH2O,   TAUSS,  QSFC1D,              & ! IN/OUT :
                  FSA,     FSR,    FIRA,     FSH,    FGEV,   SSOIL,    & ! OUT :
                  TRAD,   ESOIL,   RUNSF,   RUNSB,     SAG,    SALB,   & ! OUT :
                  QSNBOT,PONDING,PONDING1,PONDING2,    T2MB,    Q2MB,  & ! OUT :
                  EMISSI,  FPICE,    CHB2                              & ! OUT :
#ifdef WRF_HYDRO
                  , sfcheadrt(i,j)                                     &
#endif
             )


             RUNSF=ZP_THRUFAL(1)
             RUNSB=0.            ! assume that there are no subsurface runoff under the glacier.
#ifdef WRF_HYDRO
             RUNSF=ZP_THRUFAL(1)+sfcheadrt(i,j)/DT
#endif

             SNLIQ = 0
             FOO1 = MAX((ZP_LEL3L+ZP_LES3L)/2.8440E06,0.)
             FOO2 = ABS(MIN((ZP_LEL3L+ZP_LES3L)/2.8440E06,0.))

             FSA = ZP_FSA_CROCUS(1)
             FSR = ZP_FSR_CROCUS(1)
             FIRA = ZP_FIRA_CROCUS(1)
             FSH = ZP_HSNOW(1)
             FGEV = ZP_LEL3L(1)+ZP_LES3L(1)
             SSOIL=ZP_GRNDFLUX(1)
             ESOIL = FOO1(1)-FOO2(1)

             TG=ZP_SNOWTEMP(1,1)
             STC   (      1:NSOIL)=273.16

             ! If a crocus glacier cell has melted out, need to reset so NoahMP can take over.
             ! Note that NOAHMP_GLACIER call above updates SNDPTHH, so we are checking ZP_SNOWDZ instead.
             ! Also note that Crocus can generate VERY small negative ZP_SNOWDZ, so we use a <= test.
             ! The negative outputs should probably be caught and fixed in Crocus.
             if (ZP_SNOWDZ(1,1) .le. 0.0) then
               print *, "Crocus glacier cell has melted out. Switching to NoahMP.", i, j
               GLACR = 0
               ! Resetting soil moisture to max possible for a soil (smc=1 while glacier).
               ! This will not conserve mass, but avoids unphysical condition when we transition to NoahMP.
               ! Scaling liquid content based on original ratio (likely small since frozen).
               if (all(smc .gt. 0.)) then
                 liq_frac = smh2o/smc
                 smc = min(smc, parameters%smcmax)
                 smh2o = smc*liq_frac
               endif
             end if

             !----------------
          ENDIF ! If not (ZP_SNOWDZ(1,1) .eq. 0.0 .and. ZP_SRSNOW(1) .eq. 0.0)
                ! If crocus is not running, use the original NOAH-MP glacier
       ELSE IF (crocus_opt /= 0 .and. &
            GLACINFOH .ne. 1 .and. &
            VEGTYP == ISICE_TABLE) THEN ! all other glacier grid points
          ICE = -1
          GLACR= 1
          CALL NOAHMP_OPTIONS_GLACIER(IOPT_ALB  ,IOPT_SNF  ,IOPT_TBOT, IOPT_STC, IOPT_GLA )
          TBOT = MIN(TBOT,263.15) ! set deep temp to at most -10C

          CALL NOAHMP_GLACIER(     I,       J,    COSZ,   NSNOW,   NSOIL,      DT, & ! IN : Time/Space/Model-related
               T_ML,    P_ML,    U_ML,    V_ML,    Q_ML,    SWDN,  & ! IN : Forcing
               PRCP,    LWDN,    TBOT,    Z_ML, FICEOLD,   ZSOIL,  & ! IN : Forcing
               parameters%swe_limit,                               &
               QSNOW, QRAIN, SNEQVO,  ALBOLD,   CM,   CH,   ISNOW, & ! IN/OUT :
               SWE,     SMC,   ZSNSO,  SNDPTH,   SNICE,   SNLIQ,   & ! IN/OUT :
               TG,     STC,   SMH2O,   TAUSS,  QSFC1D,             & ! IN/OUT :
               FSA,     FSR,    FIRA,     FSH,    FGEV,   SSOIL,   & ! OUT :
               TRAD,   ESOIL,   RUNSF,   RUNSB,     SAG,    SALB,  & ! OUT :
               QSNBOT,PONDING,PONDING1,PONDING2,    T2MB,    Q2MB, & ! OUT :
               EMISSI,  FPICE,    CHB2                             & ! OUT :
#ifdef WRF_HYDRO
               , sfcheadrt(i,j)                                    &
#endif
               )
       ENDIF
#endif

#ifndef NOAHMP_GPU_BODY
       IF ((crocus_opt == 0 .and. VEGTYP == ISICE_TABLE) .or. GLACR == 1) THEN
         FSNO   = 1.0
         TV     = undefined_value     ! Output from standard Noah-MP undefined for glacier points
         TGB    = TG
         CANICE = undefined_value
         CANLIQ = undefined_value
         EAH    = undefined_value
         TAH    = undefined_value
         FWET   = undefined_value
         WSLAKE = undefined_value
         ZWT    = undefined_value
         WA     = undefined_value
         WT     = undefined_value
         LFMASS = undefined_value
         RTMASS = undefined_value
         STMASS = undefined_value
         WOOD   = undefined_value
         STBLCP = undefined_value
         FASTCP = undefined_value
         PLAI   = undefined_value
         PSAI   = undefined_value
         T2MV   = undefined_value
         Q2MV   = undefined_value
         NEE    = undefined_value
         GPP    = undefined_value
         NPP    = undefined_value
         FVEGMP = 0.0
         ECAN   = undefined_value
         ETRAN  = undefined_value
         APAR   = undefined_value
         PSN    = undefined_value
         SAV    = undefined_value
         RSSUN  = undefined_value
         RSSHA  = undefined_value
         BGAP   = undefined_value
         WGAP   = undefined_value
         TGV    = undefined_value
         CHV    = undefined_value
         CHB    = CH
         IRC    = undefined_value
         IRG    = undefined_value
         SHC    = undefined_value
         SHG    = undefined_value
         EVG    = undefined_value
         GHV    = undefined_value
         IRB    = FIRA
         SHB    = FSH
         EVB    = FGEV
         GHB    = SSOIL
         TR     = undefined_value
         EVC    = undefined_value
         CHLEAF = undefined_value
         CHUC   = undefined_value
         CHV2   = undefined_value
         FCEV   = undefined_value
         FCTR   = undefined_value
         Z0WRF  = 0.002
         QFX(I,J) = ESOIL
         LH (I,J) = FGEV
         ALBSND = undefined_value
         ALBSNI = undefined_value

      ELSE
#endif
         ICE=0 ! Neither sea ice or land ice.

#ifndef NOAHMP_GPU_BODY
         if (crocus_opt /= 0 .and. GLACINFOH == 1) then
            IF (PLAI .lt. -1000) THEN
               PLAI = 0.5            ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (TAH .lt. -1000) THEN
               TAH = 273.2           ! trude test. Glacier points does not have a TAH value (-1e+36). Give TAH a value after glaicer has melted.
            endif
            IF (EAH .lt. -1000) THEN
               EAH = 750             ! trude test. Glacier points does not have a EAH value (-1e+36). Give EAH a value  after glaicer has melted.
            endif
            IF (FWET .lt. -1000) THEN
               FWET = 0.05           ! trude test. Glacier points does not have a FWET value (-1e+36). Give FWET a value  after glaicer has melted.
            endif
            IF (CANLIQ .lt. -1000) THEN
               CANLIQ = 0.05         ! trude test. Glacier points does not have a CANLIQ value (-1e+36). Give CANLIQ a value  after glaicer has melted.
            endif
            IF (CANICE .lt. -1000) THEN
               CANICE = 0.00         ! trude test. Glacier points does not have a CANICE value (-1e+36). Give CANICE a value  after glaicer has melted.
            endif
            IF (TV .lt. -1000) THEN
               TV = T_ML +0.5        ! trude test. Glacier points does not have a TV value (-1e+36). Give TV a value  after glaicer has melted.
            endif
            IF (TG .le. -1000) THEN
               TG = T_ML +1.         ! trude test. Glacier points does not have a TG value (-1e+36). Give TG a value  after glaicer has melted.
            endif
            ! IF (ZSNSO(1) .le. -1000) THEN
            !    ZSNSO(:) = 0.       ! trude test. Glacier points does not have a ZSNSO(1) value (-1e+36). Give ZSNSO(1) a value  after glaicer has melted.
            ! endif
            ! next varables could probably be defined from input somewhere
            IF (ZWT .lt. -1000) THEN
               ZWT = 2.5             ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WA .lt. -1000) THEN
               WA = 4900.            ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WT .lt. -1000) THEN
               WT = 4900.            ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WSLAKE .lt. -1000) THEN
               WSLAKE = 0.           ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (LFMASS .lt. -1000) THEN
               LFMASS = 6.68219      ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (RTMASS .lt. -1000) THEN
               RTMASS = 500.         ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (STMASS .lt. -1000) THEN
               STMASS = 17.82        ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (WOOD .lt. -1000) THEN
               WOOD = 500.           ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (STBLCP .lt. -1000) THEN
               STBLCP = 1000.        ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (FASTCP .lt. -1000) THEN
               FASTCP = 1000.        ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
            IF (PSAI .lt. -1000) THEN
               PSAI = 0.49           ! trude test. Glacier points does not have a LAI value (-1e+36). Give LAI a value.
            endif
         end if ! crocus_opt /= 0
#endif


         CALL NOAHMP_SFLX (parameters, &
            I       , J       , LAT     , YEARLEN , JULIAN  , COSZ    , & ! IN : Time/Space-related
            DT      , DX      , DZ8W1D  , NSOIL   , ZSOIL   , NSNOW   , & ! IN : Model configuration
            FVEG    , FVGMAX  , VEGTYP  , ICE     , IST     , CROPTYPE, & ! IN : Vegetation/Soil characteristics
            SMCEQ   ,                                                   & ! IN : Vegetation/Soil characteristics
            T_ML    , P_ML    , PSFC    , U_ML    , V_ML    , Q_ML    , & ! IN : Forcing
            QC      , SWDN    , LWDN    ,                               & ! IN : Forcing
	    PRCPCONV, PRCPNONC, PRCPSHCV, PRCPSNOW, PRCPGRPL, PRCPHAIL, & ! IN : Forcing
            TBOT    , CO2PP   , O2PP    , FOLN    , FICEOLD , Z_ML    , & ! IN : Forcing
            ALBOLD  , SNEQVO  ,                                         & ! IN/OUT :
            STC     , SMH2O   , SMC     , TAH     , EAH     , FWET    , & ! IN/OUT :
            CANLIQ  , CANICE  , TV      , TG    , QSFC1D, QSNOW, QRAIN, & ! IN/OUT :
            ISNOW   , ZSNSO   , SNDPTH  , SWE     , SNICE   , SNLIQ   , & ! IN/OUT :
            ZWT     , WA      , WT      , WSLAKE  , LFMASS  , RTMASS  , & ! IN/OUT :
            STMASS  , WOOD    , STBLCP  , FASTCP  , PLAI    , PSAI    , & ! IN/OUT :
            CM      , CH      , TAUSS   ,                               & ! IN/OUT :
            GRAIN   , GDD     , PGS     ,                               & ! IN/OUT
            SMCWTD  ,DEEPRECH , RECH    ,                               & ! IN/OUT :
            Z0WRF   ,                                                   &
            FSA     , FSR     , FIRA    , FSH     , SSOIL   , FCEV    , & ! OUT :
            FGEV    , FCTR    , ECAN    , ETRAN   , ESOIL   , TRAD    , & ! OUT :
            TGB     , TGV     , T2MV    , T2MB    , Q2MV    , Q2MB    , & ! OUT :
            RUNSF   , RUNSB   , APAR    , PSN     , SAV     , SAG     , & ! OUT :
            FSNO    , NEE     , GPP     , NPP     , FVEGMP  , SALB    , & ! OUT :
            QSNBOT  , PONDING , PONDING1, PONDING2, RSSUN   , RSSHA   , & ! OUT :
            ALBSND  , ALBSNI  ,                                         & ! OUT :
            BGAP    , WGAP    , CHV     , CHB     , EMISSI  ,           & ! OUT :
            SHG     , SHC     , SHB     , EVG     , EVB     , GHV     , & ! OUT :
	    GHB     , IRG     , IRC     , IRB     , TR      , EVC     , & ! OUT :
	    CHLEAF  , CHUC    , CHV2    , CHB2    , FPICE   , PAHV    , &
            PAHG    , PAHB    , PAH     , LAISUN  , LAISHA  , RB        &
#ifdef WRF_HYDRO
            , sfcheadrt(i,j)                               &
#endif
            )            ! OUT :

            QFX(I,J) = ECAN + ESOIL + ETRAN
            LH       (I,J)                = FCEV + FGEV + FCTR

#ifndef NOAHMP_GPU_BODY
   ENDIF ! glacial split ends
#endif

#ifdef WRF_HYDRO

!---LPR Attention: lpr added this part 2013-09-04 below to avoid restart NaN values----
!----------------- which may cause the RAPID crash--------------------------
!yw    if(isnan(RUNSF)) then
     if((RUNSF+1.0) .eq. RUNSF) then
         RUNSF   = 0
         RUNSB   = 0
     endif

!----lpr add end------------------------------------------------------------------------

!AD_CHANGE: Glacier cells can produce small negative subsurface runoff for mass balance.
!           This will crash channel routing, so only pass along positive runoff.

     if((RUNSF+1.0) .eq. RUNSF) then
         RUNSF   = 0
         RUNSB   = 0
#ifdef HYDRO_D
        print*, "Warning: NAN found from RUNSF and set to 0."
#endif
     endif

            soldrain(i,j) = max(RUNSB*dt, 0.)        !mm , underground runoff
            INFXSRT(i,j) = RUNSF*dt        !mm , surface runoff

#endif


! INPUT/OUTPUT

             TSK      (I,J)                = TRAD
             HFX      (I,J)                = FSH
             GRDFLX   (I,J)                = SSOIL
	     SMSTAV   (I,J)                = 0.0  ! [maintained as Noah consistency]
             SMSTOT   (I,J)                = 0.0  ! [maintained as Noah consistency]
             SFCRUNOFF(I,J)                = SFCRUNOFF(I,J) + RUNSF * DT
             UDRUNOFF (I,J)                = UDRUNOFF(I,J)  + RUNSB * DT
#ifdef WRF_HYDRO
             if(present(ACCPRCP)) ACCPRCP  (I,J)                = ACCPRCP(I,J) + PRCP * DT
             if(present(ACCECAN)) ACCECAN  (I,J)                = ACCECAN(I,J) + ECAN * DT
             if(present(ACCETRAN)) ACCETRAN (I,J)                = ACCETRAN(I,J) + ETRAN * DT
             if(present(ACCEDIR)) ACCEDIR  (I,J)                = ACCEDIR(I,J) + ESOIL * DT

	     ! Top 2 layer soil saturation
             if(present(SOILSAT_TOP)) SOILSAT_TOP (I,J)           = SUM(SMC(1:2) * DZS(1:2)) / SUM(parameters%smcmax(1:2) * DZS(1:2))
	     ! Soil column integrated soil saturation
             if(present(SOILSAT)) SOILSAT (I,J)  = SUM(SMC(1:NSOIL) * DZS(1:NSOIL)) / SUM(parameters%smcmax(1:NSOIL) * DZS(1:NSOIL))
	     ! Soil column integrated soil ice fraction
	     if(present(SOILICE)) SOILICE (I,J)  = 1. - ( SUM(SMH2O(1:NSOIL) * DZS(1:NSOIL)) / SUM(SMC(1:NSOIL) * DZS(1:NSOIL)) )
             ! Snowpack average temperature (weighted by layer mass)
             if (present(SNOWT_AVG)) then
		if ( SUM(SNICE(-NSNOW+1:0) + SNLIQ(-NSNOW+1:0)) .gt. 0 ) then
		  SNOWT_AVG (I,J)  = SUM(STC(-NSNOW+1:0) * (SNICE(-NSNOW+1:0) + SNLIQ(-NSNOW+1:0))) / SUM(SNICE(-NSNOW+1:0) + SNLIQ(-NSNOW+1:0))
		else
		  SNOWT_AVG (I,J) = undefined_value
		endif
	     endif
#endif
             IF ( SALB > -999 ) THEN
                ALBEDO(I,J)                = SALB
             ENDIF
             SNOWC    (I,J)                = FSNO
             SMOIS    (I,      1:NSOIL,J)  = SMC   (      1:NSOIL)
             SH2O     (I,      1:NSOIL,J)  = SMH2O (      1:NSOIL)
             TSLB     (I,      1:NSOIL,J)  = STC   (      1:NSOIL)
             SNOW     (I,J)                = SWE
             SNOWH    (I,J)                = SNDPTH
             CANWAT   (I,J)                = CANLIQ + CANICE
             ACSNOW   (I,J)                = ACSNOW(I,J) + PRCP*DT * FPICE ! mm
             ACSNOM   (I,J)                = ACSNOM(I,J) + QSNBOT*DT + PONDING + PONDING1 + PONDING2
             EMISS    (I,J)                = EMISSI
             QSFC     (I,J)                = QSFC1D

             ISNOWXY  (I,J)                = ISNOW
             TVXY     (I,J)                = TV
             TGXY     (I,J)                = TG
             CANLIQXY (I,J)                = CANLIQ
             CANICEXY (I,J)                = CANICE
             EAHXY    (I,J)                = EAH
             TAHXY    (I,J)                = TAH
             CMXY     (I,J)                = CM
             CHXY     (I,J)                = CH
             FWETXY   (I,J)                = FWET
             SNEQVOXY (I,J)                = SNEQVO
             ALBOLDXY (I,J)                = ALBOLD
             QSNOWXY  (I,J)                = QSNOW
             QRAINXY  (I,J)                = QRAIN
             WSLAKEXY (I,J)                = WSLAKE
             ZWTXY    (I,J)                = ZWT
             WAXY     (I,J)                = WA
             WTXY     (I,J)                = WT
             TSNOXY   (I,-NSNOW+1:    0,J) = STC   (-NSNOW+1:    0)
             ZSNSOXY  (I,-NSNOW+1:NSOIL,J) = ZSNSO (-NSNOW+1:NSOIL)
             SNICEXY  (I,-NSNOW+1:    0,J) = SNICE (-NSNOW+1:    0)
             SNLIQXY  (I,-NSNOW+1:    0,J) = SNLIQ (-NSNOW+1:    0)
             LFMASSXY (I,J)                = LFMASS
             RTMASSXY (I,J)                = RTMASS
             STMASSXY (I,J)                = STMASS
             WOODXY   (I,J)                = WOOD
             STBLCPXY (I,J)                = STBLCP
             FASTCPXY (I,J)                = FASTCP
             XLAIXY   (I,J)                = PLAI
             XSAIXY   (I,J)                = PSAI
             TAUSSXY  (I,J)                = TAUSS

! OUTPUT

             Z0       (I,J)                = Z0WRF
             ZNT      (I,J)                = Z0WRF
             T2MVXY   (I,J)                = T2MV
             T2MBXY   (I,J)                = T2MB
             Q2MVXY   (I,J)                = Q2MV/(1.0 - Q2MV)  ! specific humidity to mixing ratio
             Q2MBXY   (I,J)                = Q2MB/(1.0 - Q2MB)  ! consistent with registry def of Q2
             TRADXY   (I,J)                = TRAD
             NEEXY    (I,J)                = NEE
             GPPXY    (I,J)                = GPP
             NPPXY    (I,J)                = NPP
             FVEGXY   (I,J)                = FVEGMP
             RUNSFXY  (I,J)                = RUNSF
             RUNSBXY  (I,J)                = RUNSB
             ECANXY   (I,J)                = ECAN
             EDIRXY   (I,J)                = ESOIL
             ETRANXY  (I,J)                = ETRAN
             FSAXY    (I,J)                = FSA
             FIRAXY   (I,J)                = FIRA
             APARXY   (I,J)                = APAR
             PSNXY    (I,J)                = PSN
             SAVXY    (I,J)                = SAV
             SAGXY    (I,J)                = SAG
             RSSUNXY  (I,J)                = RSSUN
             RSSHAXY  (I,J)                = RSSHA
             IF(SWE > 0.0) THEN
               ALBSNDXY (I,:,J)            = ALBSND   !snow albedo (direct)
               ALBSNIXY (I,:,J)            = ALBSNI   !snow albedo (diffuse)
             ELSE
               ALBSNDXY (I,:,J)            = 0.0   !snow albedo (direct)
               ALBSNIXY (I,:,J)            = 0.0   !snow albedo (diffuse)
             ENDIF
             BGAPXY   (I,J)                = BGAP
             WGAPXY   (I,J)                = WGAP
             TGVXY    (I,J)                = TGV
             TGBXY    (I,J)                = TGB
             CHVXY    (I,J)                = CHV
             CHBXY    (I,J)                = CHB
             IRCXY    (I,J)                = IRC
             IRGXY    (I,J)                = IRG
             SHCXY    (I,J)                = SHC
             SHGXY    (I,J)                = SHG
             EVGXY    (I,J)                = EVG
             GHVXY    (I,J)                = GHV
             IRBXY    (I,J)                = IRB
             SHBXY    (I,J)                = SHB
             EVBXY    (I,J)                = EVB
             GHBXY    (I,J)                = GHB
             TRXY     (I,J)                = TR
             EVCXY    (I,J)                = EVC
             CHLEAFXY (I,J)                = CHLEAF
             CHUCXY   (I,J)                = CHUC
             CHV2XY   (I,J)                = CHV2
             CHB2XY   (I,J)                = CHB2
             RECHXY   (I,J)                = RECHXY(I,J) + RECH*1.E3 !RECHARGE TO THE WATER TABLE
             DEEPRECHXY(I,J)               = DEEPRECHXY(I,J) + DEEPRECH
             SMCWTDXY(I,J)                 = SMCWTD

#ifndef NOAHMP_GPU_BODY
             if (crocus_opt /= 0) then
                PSNOWSWEXY(I,1:act_level,J)   = ZP_SNOWSWE(1,1:act_level)
                PSNOWRHOXY(I,1:act_level,J)   = ZP_SNOWRHO(1,1:act_level)
                PSNOWHEATXY(I,1:act_level,J)  = ZP_SNOWHEAT(1,1:act_level)
                PSNOWGRAN1XY(I,1:act_level,J) = ZP_SNOWGRAN1(1,1:act_level)
                PSNOWGRAN2XY(I,1:act_level,J) = ZP_SNOWGRAN2(1,1:act_level)
                PSNOWHISTXY(I,1:act_level,J)  = ZP_SNOWHIST(1,1:act_level)
                PSNOWAGEXY(I,1:act_level,J)   = ZP_SNOWAGE(1,1:act_level)
                PSNOWLIQXY(I,1:act_level,J)   = ZP_SNOWLIQ(1,1:act_level)
                PSNOWTEMPXY(I,1:act_level,J)  = ZP_SNOWTEMP(1,1:act_level)
                PSNOWDZXY(I,1:act_level,J)    = ZP_SNOWDZ(1,1:act_level)

                PSNOWALBXY(I,J)     = ZP_SNOWALB(1)
                PSNOWTHRUFALXY(I,J) = ZP_THRUFAL(1)*DT
                FLOW_ICE(I,J)       = FLOW_ICE(I,J)+ZFLOW_ICE(1)*DT
                FLOW_SNOW(I,J)      = FLOW_SNOW(I,J)+ZFLOW_SNOW(1)*DT
                PSNOWHEIGHTXY(I,J)  = sum(PSNOWDZXY(I,:,J))
                PSNOWTOTSWEXY(I,J)  = sum(PSNOWSWEXY(I,:,J))

                if (GLACINFO(I,J).eq.1 .and. PSNOWHEIGHTXY(I,J).gt.0) then
                   ALBEDO   (I,J) = ZP_SNOWALB(1)
                   SNOW     (I,J) = PSNOWTOTSWEXY(I,J)
                   SNOWH    (I,J) = PSNOWHEIGHTXY(I,J)
                   ACSNOM   (I,J) = FLOW_ICE(I,J)+FLOW_SNOW(I,J)
                   CANWAT   (I,J) = 0.
#ifdef WRF_HYDRO
                   if(present(ACCETRAN)) ACCETRAN(I,J) = 0.
                   if(present(ACCECAN))  ACCECAN(I,J)  = 0.
                   if(present(ACCEDIR))  ACCEDIR(I,J)  = ACCEDIR(I,J) + (zp_evap(1)*DT) - (ESOIL*DT)
                   if(present(SOILSAT_TOP)) SOILSAT_TOP (I,J) = undefined_value
                   if(present(SOILSAT))   SOILSAT(I,J) = undefined_value
#endif
                endif
             end if ! crocus_opt /= 0
#endif
          ENDIF                                                         ! endif of land-sea test
