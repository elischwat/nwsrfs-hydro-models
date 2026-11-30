subroutine sacsnow(n_hrus, dt, sim_length, year, month, day, hour, &
    latitude, elev, &
    sac_pars, &
    peadj, pxadj, &
    snow_pars, &
    init_swe, &
    map, ptps, mat, etd, &
    return_states, &
    tci, aet, uztwc, uzfwc, lztwc, lzfsc, lzfpc, adimc, &
    roimp, sdro, ssur, sif, bfs, bfp, &
    swe, aesc, neghs, liqw, raim, psfall, prain, &
    swe_assim, ae_assim)
    ! TODO: add new input variable that contains SWE states for each timestep, an array of length sim_length

! !     Subroutine Description
! !     -----------------------------------
! !     The sacsnow subroutine is a wrapper to run SNOW17 and
! !     SAC-SMA models, returning total channel inflow and
! !     optionally model states
! !
! !     Arguments
! !     -----------------------------------
! !     INPUTS
! !     n_hrus:  Number of zones(integer)
! !     dt:  model timestep in seconds (integer)
! !     sim_length: length of simulation in days (integer)
! !     year:  The year associated with each time step (integer array)
! !     month:  The month associated with each time step (integer array)
! !     day:  The day associated with each time step (integer array)
! !     hour:  The hour associated with each time step (integer array)
! !     latitude: centroid latitude for each zone in decimal degrees (double array)
! !     elev:  mean elevation for each zone in meters (double array)
! !     sac_pars: (double array): SAC-SMA parameters for each zone.  See line below for order of parameters (double array)
! !     uztwm, uzfwm, lztwm, lzfpm, lzfsm, adimp, uzk, lzpk, lzsk, zperc, rexp, pctim, pfree, riva, side, rserv, efc
! !     peadj, pxadj: (double array):  zone specific etd (peadj) and map (pxadj) multiplication factor
! !     init_swe: (double array):  zone specific initial SWE in mm (double array)
! !     snow_pars:  (double array): Snow17 parameters for each zone.  See line below for order of parameters (double array)
! !     scf, mfmax, mfmin, uadj, si, nmf, tipm, mbase, plwhc, daygm, adc_a, adc_b, adc_c,
! !     map, ptps, mat,etd: (double array):  precipitation as mm, precent precipitation as snow as decimal,
! !                                          temperature as DegC, and evaporation demand as mm (double array)
! !     return_states: option to return SNOW17 and SAC-SMA states array or return TCI only(logical)
! !     OUTPUTS
! !     tci:  total channel inflow for each zone in mm (double array)
! !     aet:  actual evapotranspiration for each zone as mm (double array)
! !     uztwc, uzfwc, lztwc, lzfsc, lzfpc, adimc:  SAC-SMA content or state for each zone as mm (double array)
! !     roimp, sdro, ssur, sif, bfs, bfp:  tci contribution from each SAC-SMA runoff source form each zone
! !     swe, aesc, neghs, liqw, raim, psfall, prain:  Snow17 state for each zone (double array)
! !     swe_assim: SWE time series, used for data assimilation 
! !     ae_assim: areal extent time series, used for data assimilation 

    ! ! zone info 
    ! latitude, elev, &
    ! ! sac-sma params in a matrix, see the variable declaration
    ! sac_pars, &
    ! ! zone specific etd (peadj) and map (pxadj) adjustments 
    ! peadj, pxadj, &
    ! ! snow17 params in a matrix, see the variable declaration
    ! snow_pars, & 
    ! ! initial state value for swe 
    ! init_swe, & 
    ! ! forcings 
    ! map, ptps, mat, etd, &
    ! ! outputs
    ! tci, aet, uztwc, uzfwc, lztwc, lzfsc, lzfpc, adimc, &
    ! swe, aesc, neghs, liqw, raim, psfall, prain)

  use utilities

  implicit none

  double precision, parameter:: pi=3.141592653589793238462643383279502884197d0
  double precision, parameter:: sec_day = 86400.     !seconds in a day
  double precision, parameter:: sec_hour = 3600.     !seconds in an hour
  integer, parameter:: sp = KIND(1.0)
  integer:: k

  logical:: return_states

  integer, intent(in):: n_hrus ! number of zones

  ! sac pars matrix 
  ! uztwm, uzfwm, lztwm, lzfpm, lzfsm, adimp, uzk, lzpk, lzsk, zperc, rexp, pctim, pfree, riva, side, rserv, efc
  double precision, dimension(17,n_hrus), intent(in):: sac_pars 

  ! snow pars marix 
  ! scf, mfmax, mfmin, uadj, si, nmf, tipm, mbase, plwhc, daygm, adc_a, adc_b, adc_c
  double precision, dimension(13,n_hrus), intent(in):: snow_pars 

  ! this code is currently not set up to do any timestep less than 1 hour, 
  ! nor could it do fractional hour timesteps.
  integer, intent(in):: dt    ! model timestep in seconds
  integer:: dt_hours          ! model timestep in hours
  integer:: ts_per_day, ts_per_year

  ! initial states for a cold start run
  ! used in all model HRUs
  ! model state variables not listed start at 0
  double precision, dimension(6):: spin_up_start_states, spin_up_end_states
  integer:: spin_up_counter, spin_up_max_iter
  double precision:: pdiff
  double precision, dimension(n_hrus):: init_swe, init_uztwc, init_uzfwc, init_lztwc, init_lzfsc, &
          init_lzfpc, init_adimc

  ! SAC_model params & other key inputs in the sace param file
  !character(len = 20), dimension(n_hrus) :: hru_id   ! local hru id
  double precision, dimension(n_hrus):: uztwm, uzfwm, uzk, pctim, adimp, zperc, rexp, &
                                lztwm, lzfsm, lzfpm, lzsk, lzpk, pfree, &
                                riva, side, rserv, efc, peadj, pxadj

  ! Snow17_model params 
  double precision, dimension(n_hrus), intent(in):: latitude   ! decimal degrees
  double precision, dimension(n_hrus), intent(in):: elev       ! m
  double precision, dimension(n_hrus):: scf, mfmax, mfmin, uadj, si, nmf, tipm, mbase, plwhc, daygm
  double precision, dimension(n_hrus):: pxtemp ! not used, set to zero
  double precision, dimension(n_hrus):: adc_a, adc_b, adc_c ! areal depletion curve parameters ax^b+(1-a)x^c
  double precision, dimension(11) :: adc_y, adc_x ! different for each hru
  double precision::  adc_x_crawl, adc_y_crawl, adc_step_crawl, adc_sf

  ! local variables
  integer:: nh,i,j          ! AWW index for looping through areas
  integer:: sim_length   ! length of simulation (days)

  ! single precision sac-sma and snow variables
  ! these are single precision so as to be supplied to 
  ! NWS f77 models 
  real(sp):: uztwc_sp, uzfwc_sp, lztwc_sp, lzfsc_sp, lzfpc_sp, adimc_sp
  real(sp):: roimp_sp, sdro_sp, ssur_sp, sif_sp, bfs_sp, bfp_sp
  ! snow-17 carry over variables
  double precision:: pa       ! snow-17 surface pressure
  real(sp):: taprev_sp    ! carry over variable
  real(sp), dimension(19):: cs       ! carry over variable array

  !swe calculation varibles
  double precision::  TEX

  ! sac-sma state variables
  double precision, dimension(sim_length ,n_hrus), intent(out):: uztwc, uzfwc, lztwc, lzfsc, lzfpc, adimc
  double precision, dimension(sim_length ,n_hrus), intent(out):: roimp, sdro, ssur, sif, bfs, bfp
  ! snow state variables
  double precision, dimension(sim_length ,n_hrus), intent(out):: swe, aesc, neghs, liqw, raim, psfall,prain
  integer:: nexlag


  ! sac-sma output variables and channel inflow
  real(sp):: aet_sp, tci_sp
  double precision, dimension(sim_length ,n_hrus), intent(out):: tci, aet

  ! snow-17 output variables  
  real(sp):: raim_sp, snowh_sp, sneqv_sp, snow_sp, psfall_sp, prain_sp, aesc_sp

  ! date variables
  integer, dimension(sim_length), intent(in):: year, month, day, hour
  integer:: houri

  ! atmospheric forcing variables
  !f2py intent(in,out) map, etd
  double precision, dimension(sim_length, n_hrus), intent(inout):: map, etd
  double precision, dimension(sim_length, n_hrus), intent(in):: ptps, mat, swe_assim, ae_assim
  double precision:: map_step, etd_step

  ! initilize outputs 
  tci = 0
  if(return_states)then
    aet = 0 
    uztwc = 0 
    uzfwc = 0 
    lztwc = 0 
    lzfsc = 0 
    lzfpc = 0 
    adimc = 0 
    roimp = 0
    sdro = 0
    ssur = 0
    sif = 0 
    bfs = 0 
    bfp =0
    swe = 0
    aesc = 0
    neghs = 0
    liqw = 0
    raim = 0
    psfall = 0
    prain = 0
  end if

  ! pull out sac params to separate variables
  uztwm = sac_pars(1,:)
  uzfwm = sac_pars(2,:)
  lztwm = sac_pars(3,:)
  lzfpm = sac_pars(4,:)
  lzfsm = sac_pars(5,:)
  adimp = sac_pars(6,:)
    uzk = sac_pars(7,:)
   lzpk = sac_pars(8,:)
   lzsk = sac_pars(9,:)
  zperc = sac_pars(10,:)
   rexp = sac_pars(11,:)
  pctim = sac_pars(12,:)
  pfree = sac_pars(13,:)
   riva = sac_pars(14,:)
   side = sac_pars(15,:)
  rserv = sac_pars(16,:)
    efc = sac_pars(17,:)

  ! pull out snow params to separate variables
    scf = snow_pars(1,:)
  mfmax = snow_pars(2,:)
  mfmin = snow_pars(3,:)
   uadj = snow_pars(4,:)
     si = snow_pars(5,:)
    nmf = snow_pars(6,:)
   tipm = snow_pars(7,:)
  mbase = snow_pars(8,:)
  plwhc = snow_pars(9,:)
  daygm = snow_pars(10,:)
  adc_a = snow_pars(11,:)
  adc_b = snow_pars(12,:)
  adc_c = snow_pars(13,:)

  ts_per_day = 86400/dt
  dt_hours = dt/3600
  
  ! write(*,*)'Timesteps per day:',ts_per_day

  ! this is not used, since ptps is input, but set it just so its not empty
  pxtemp = 0 

  ! ========================= ZONE AREA LOOP ========================================================
  !   loop through the zones, running the lumped model code for each

  do nh=1,n_hrus
    ! print*, 'Running area',nh,'out of',n_hrus

    ! print run dates
    ! write(*,*)'  start:',year(1), month(1), day(1), hour(1)
    ! write(*,*)'    end:',year(sim_length), month(sim_length), day(sim_length), hour(sim_length)

    ! set the areal depletion curve based on parameters ax^b+(1-a)x^c
    ! 0 < a < 1; b, c > 0 
    ! if b < 1 & c < 1 curve is concave up
    ! if b > 1 & c > 1 curve is concave up
    ! if b < 1 & c > 1 OR b > 1 & c < 1 curve is s-shaped
    ! "A value of As = 0.05 is used for a W/Ai = 0.0 ratio so that small amounts of snow
    ! don't continue to exist well past the time when all the snow is gone in nature."
    ! - snow 17 manual
    ! adc = adc_a(nh)*adc_y**adc_b(nh)+(1.-adc_a(nh))*adc_y**adc_c(nh)
    ! do i=1,11
    !   if(adc(i) < 0.05) adc(i) = 0.05
    ! end do
    
    adc_y = (/ 0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0 /)
    adc_step_crawl = .0001
    adc_sf = 1/adc_step_crawl
    adc_x_crawl = 1+adc_step_crawl
    adc_y_crawl = 1+adc_step_crawl
    do i = 11,1,-1
      do while (int(adc_y_crawl*adc_sf) > int(adc_y(i)*adc_sf) .and. int(adc_x_crawl*adc_sf) > int(.05*adc_sf))
        adc_x_crawl = adc_x_crawl - adc_step_crawl
        adc_y_crawl = adc_a(nh)*adc_x_crawl**adc_b(nh)+(1.-adc_a(nh))*adc_x_crawl**adc_c(nh)
      end do
      ! write(*,*) adc_x_crawl, adc_y_crawl
      adc_x(i) = adc_x_crawl
    end do
    
    ! get sfc_pressure (pa is estimate by subroutine, needed by snow17 call)
    pa = sfc_pressure(elev(nh))
  
    ! =============== Spin up procedure =====================================

    ! starting values
    spin_up_start_states = 1d0 
    spin_up_end_states = 0d0
    pdiff = 1d0
    ts_per_year = ts_per_day * 365
    spin_up_counter = 0
    spin_up_max_iter = 50

    do while (pdiff > 0.01 .and. spin_up_counter < spin_up_max_iter)

      spin_up_counter = spin_up_counter + 1

      ! put the ending states from the previous iteration as the starting states 
      uztwc_sp = real(spin_up_end_states(1))
      uzfwc_sp = real(spin_up_end_states(2))
      lztwc_sp = real(spin_up_end_states(3))
      lzfsc_sp = real(spin_up_end_states(4))
      lzfpc_sp = real(spin_up_end_states(5))
      adimc_sp = real(spin_up_end_states(6))

      ! inital swe will usually be 0, except for glaciers 
      cs(1) = real(init_swe(nh))
      ! set the rest to zero
      cs(2:19) = 0.0
      taprev_sp = real(mat(1,nh))

      psfall_sp = real(0)
      prain_sp = real(0)
      aesc_sp = real(0)
      roimp_sp = real(0)
      sdro_sp = real(0)
      ssur_sp = real(0)
      sif_sp = real(0)
      bfs_sp = real(0)
      bfp_sp = real(0)
      

      ! run for 1 year 
      do i = 1,ts_per_year

        ! apply pe and px adjustments (zone-wise) for the current timestep
        map_step = map(i,nh) * pxadj(nh)
        etd_step = etd(i,nh) * peadj(nh)

        call exsnow19(int(dt/sec_hour,4),int(day(i),4),int(month(i),4),int(year(i),4),&
            !SNOW17 INPUT AND OUTPUT VARIABLES
            real(map_step), real(ptps(i,nh)), real(mat(i,nh)), &
            raim_sp, sneqv_sp, snow_sp, snowh_sp, psfall_sp, prain_sp, aesc_sp,&
            !SNOW17 PARAMETERS
            !ALAT,SCF,MFMAX,MFMIN,UADJ,SI,NMF,TIPM,MBASE,PXTEMP,PLWHC,DAYGM,ELEV,PA,ADC
            real(latitude(nh)), real(scf(nh)), real(mfmax(nh)), real(mfmin(nh)), &
            real(uadj(nh)), real(si(nh)), real(nmf(nh)), &
            real(tipm(nh)), real(mbase(nh)), real(pxtemp(nh)), real(plwhc(nh)), real(daygm(nh)),&
            real(elev(nh)), real(pa), real(adc_x), &
            !SNOW17 CARRYOVER VARIABLES
            cs, taprev_sp) 

        ! taprev does not get updated in place like cs does
        taprev_sp = real(mat(i,nh))

        ! modify ET demand using the effective forest cover 
        ! Anderson calb manual pdf page 232
        etd_step = efc(nh)*etd_step+(1d0-efc(nh))*(1d0-dble(aesc_sp))*etd_step
    
        call exsac(real(dt), raim_sp, real(etd_step), &
            !SAC PARAMETERS
            !UZTWM,UZFWM,UZK,PCTIM,ADIMP,RIVA,ZPERC, &
            !REXP,LZTWM,LZFSM,LZFPM,LZSK,LZPK,PFREE, &
            !SIDE,RSERV, &
            real(uztwm(nh)), real(uzfwm(nh)), real(uzk(nh)), real(pctim(nh)), &
            real(adimp(nh)), real(riva(nh)), real(zperc(nh)), &
            real(rexp(nh)), real(lztwm(nh)), real(lzfsm(nh)), real(lzfpm(nh)), &
            real(lzsk(nh)), real(lzpk(nh)), real(pfree(nh)),&
            real(side(nh)), real(rserv(nh)), &
            !SAC State variables
            uztwc_sp, uzfwc_sp, lztwc_sp, lzfsc_sp, lzfpc_sp, adimc_sp, &
            !SAC Runoff variables
            roimp_sp,sdro_sp,ssur_sp,sif_sp,bfs_sp,bfp_sp, &
            !SAC OUTPUTS
            tci_sp, aet_sp)

      end do  ! spin up 1 year loop 

      spin_up_end_states(1) = dble(uztwc_sp)
      spin_up_end_states(2) = dble(uzfwc_sp)
      spin_up_end_states(3) = dble(lztwc_sp)
      spin_up_end_states(4) = dble(lzfsc_sp)
      spin_up_end_states(5) = dble(lzfpc_sp)
      spin_up_end_states(6) = dble(adimc_sp)

      pdiff = 0.0
      do k=1,6
        ! avoid divide by zero 
        if(spin_up_start_states(k) < 0.000001)then
          cycle
        end if
        pdiff = pdiff + abs(spin_up_start_states(k)-spin_up_end_states(k))/spin_up_start_states(k)
      end do
      ! on the first iteration all the states are at zero so 
      ! artificially set pdiff and keep going
      if(spin_up_counter .eq. 1) pdiff = 1.0

      spin_up_start_states = spin_up_end_states

      ! write(*,'(7f10.3)')pdiff, spin_up_start_states

    end do 
    ! write(*,*)

    ! Save the spun up states to use for init in the full run
    init_uztwc(nh) = spin_up_end_states(1)
    init_uzfwc(nh) = spin_up_end_states(2)
    init_lztwc(nh) = spin_up_end_states(3)
    init_lzfsc(nh) = spin_up_end_states(4)
    init_lzfpc(nh) = spin_up_end_states(5)
    init_adimc(nh) = spin_up_end_states(6)

    ! =============== End spin up procedure =====================================

    ! set single precision sac state variables to initial values
    uztwc_sp = real(init_uztwc(nh))
    uzfwc_sp = real(init_uzfwc(nh))
    lztwc_sp = real(init_lztwc(nh))
    lzfsc_sp = real(init_lzfsc(nh))
    lzfpc_sp = real(init_lzfpc(nh))
    adimc_sp = real(init_adimc(nh))

    ! initialize first/main component of SWE (model 'WE')
    ! inital swe will usually be 0, except for glaciers 
    cs(1) = real(init_swe(nh))
    ! set the rest to zero
    cs(2:19) = 0.0
    taprev_sp = real(mat(1,nh))
     
    psfall_sp = real(0)
    prain_sp = real(0)
    aesc_sp = real(0)
    roimp_sp = real(0)
    sdro_sp = real(0)
    ssur_sp = real(0)
    sif_sp = real(0)
    bfs_sp = real(0)
    bfp_sp = real(0)
    
    ! DA: number of lagged-excess-water carryover slots (needed by snow17_update)
    nexlag = 5/int(dt/sec_hour) + 2

    ! =============== START SIMULATION TIME LOOP =====================================
    do i = 1,sim_length,1

      ! dummy use of the hour variable to shut the compiler up, 
      ! we may want to use the hour as an input in the future
      if(i .eq. 1) houri = hour(i)

      ! apply adjustments (zone-wise) for the current timestep
      map_step = map(i,nh) * pxadj(nh)
      etd_step = etd(i,nh) * peadj(nh) 

      call exsnow19(int(dt/sec_hour,4),int(day(i),4),int(month(i),4),int(year(i),4),&
          !SNOW17 INPUT AND OUTPUT VARIABLES
          real(map_step), real(ptps(i,nh)), real(mat(i,nh)), &
          raim_sp, sneqv_sp, snow_sp, snowh_sp, psfall_sp, prain_sp, aesc_sp,&
          !SNOW17 PARAMETERS
          !ALAT,SCF,MFMAX,MFMIN,UADJ,SI,NMF,TIPM,MBASE,PXTEMP,PLWHC,DAYGM,ELEV,PA,ADC
          real(latitude(nh)), real(scf(nh)), real(mfmax(nh)), real(mfmin(nh)), &
          real(uadj(nh)), real(si(nh)), real(nmf(nh)), &
          real(tipm(nh)), real(mbase(nh)), real(pxtemp(nh)), real(plwhc(nh)), real(daygm(nh)),&
          real(elev(nh)), real(pa), real(adc_x), &
          !SNOW17 CARRYOVER VARIABLES
          cs, taprev_sp)

      ! DA: snap SNOW-17 states to observed SWE / areal extent at the end of
      ! the step (negative or NaN obs = no update this step)
      call snow17_update(cs, nexlag, real(swe_assim(i,nh)), real(ae_assim(i,nh)), &
          real(adc_x), real(si(nh)), aesc_sp)

      ! taprev does not get updated in place like cs does
      taprev_sp = real(mat(i,nh))

      ! modify ET demand using the effective forest cover 
      ! Anderson calb manual pdf page 232
      etd_step = efc(nh)*etd_step+(1d0-efc(nh))*(1d0-dble(aesc_sp))*etd_step
  
      call exsac(real(dt), raim_sp, real(etd_step), &
          !SAC PARAMETERS
          !UZTWM,UZFWM,UZK,PCTIM,ADIMP,RIVA,ZPERC, &
          !REXP,LZTWM,LZFSM,LZFPM,LZSK,LZPK,PFREE, &
          !SIDE,RSERV, &
          real(uztwm(nh)), real(uzfwm(nh)), real(uzk(nh)), real(pctim(nh)), &
          real(adimp(nh)), real(riva(nh)), real(zperc(nh)), &
          real(rexp(nh)), real(lztwm(nh)), real(lzfsm(nh)), real(lzfpm(nh)), &
          real(lzsk(nh)), real(lzpk(nh)), real(pfree(nh)),&
          real(side(nh)), real(rserv(nh)), &
          !SAC State variables
          uztwc_sp, uzfwc_sp, lztwc_sp, lzfsc_sp, lzfpc_sp, adimc_sp, &
          !SAC Runoff variables
          roimp_sp,sdro_sp,ssur_sp,sif_sp,bfs_sp,bfp_sp, &
          !SAC OUTPUTS
          tci_sp, aet_sp)
    
      ! place state variables in output arrays
      tci(i,nh) = dble(tci_sp)

      if(return_states)then
        uztwc(i,nh) = dble(uztwc_sp)
        uzfwc(i,nh) = dble(uzfwc_sp)
        lztwc(i,nh) = dble(lztwc_sp)
        lzfsc(i,nh) = dble(lzfsc_sp)
        lzfpc(i,nh) = dble(lzfpc_sp)
        adimc(i,nh) = dble(adimc_sp)
        roimp(i,nh)=dble(roimp_sp)
        sdro(i,nh)=dble(sdro_sp)
        ssur(i,nh)=dble(ssur_sp)
        sif(i,nh)=dble(sif_sp)
        bfs(i,nh)=dble(bfs_sp)
        bfp(i,nh)=dble(bfp_sp)
        aet(i,nh) = dble(aet_sp)

        ! inout forcings to capture the pe/pxadj and efc
        map(i,nh) = map_step
        etd(i,nh) = etd_step

        raim(i,nh) = dble(raim_sp)
        psfall(i,nh) = dble(psfall_sp)
        prain(i,nh) = dble(prain_sp)
        neghs(i,nh) = dble(cs(2))
        liqw(i,nh) = dble(cs(3))
        aesc(i,nh) = dble(aesc_sp)

        nexlag = 5/int(dt/sec_hour) + 2

        TEX = 0.0
        DO j = 1,nexlag,1
          TEX = TEX+dble(cs(10+j))
        END DO

        swe(i,nh) = dble(cs(1))+dble(cs(3))+dble(cs(9))+TEX
      end if

      
      ! PQNET
      ! PRAIN
      ! PROBG
      ! PSNWRO
      ! SNSG
      ! TINDEX
      ! SWE

      ! SNOW=SXFALL
      ! RAIM=RM(1)
      ! SNEQV=TWE/1000.
      ! SNOWH=SNDPT/100.

    end do  ! ============ end simulation time loop ====================

  end do   ! ========== end of simulation areas loop   ====================

end subroutine


subroutine snow17_update(cs, nexlag, owe, osc, adc, si, aesc)
! !     Subroutine Description
! !     -----------------------------------
! !     DA: snap SNOW-17 carryover states to an observed SWE and/or areal
! !     extent of snow cover. Called right after exsnow19, so the states
! !     reported for the step equal the observations. owe/osc < 0 (or NaN)
! !     means "no observation this step" and leaves that part untouched.
! !
! !     cs:     SNOW-17 carryover array (see exsnow19.f, ~line 454)
! !     nexlag: number of lagged excess liquid water slots in cs
! !     owe:    observed total SWE (mm) = WE+LIQW+STORGE+sum(EXLAG)
! !     osc:    observed areal extent of snow cover (0-1)
! !     adc:    areal depletion curve, AESC at W/AI = 0, .1, ..., 1
! !     si:     SNOW-17 SI parameter (mm)
! !     aesc:   reported areal extent for the step, recomputed on update
  implicit none
  real, dimension(19), intent(inout) :: cs
  integer, intent(in) :: nexlag
  real, intent(in) :: owe, osc, si
  real, dimension(11), intent(in) :: adc
  real, intent(inout) :: aesc
  real :: twe_tot, f, twe, oc, r, ai
  integer :: n
  logical :: updated

  updated = .false.

  ! ---- 1. SWE: rescale every water-holding state ---------------------
  if (owe >= 0.0) then                      ! false for NaN too
    updated = .true.
    twe_tot = cs(1) + cs(3) + cs(9) + sum(cs(11:10+nexlag))
    if (owe == 0.0) then                    ! obs: no snow -> same as ZERO19
      cs = 0.0
      aesc = 0.0
      return                                ! SWE obs wins over cover obs
    else if (twe_tot > 0.0) then
      f = owe / twe_tot
      cs(1) = cs(1) * f                     ! WE
      cs(2) = cs(2) * f                     ! NEGHS (cold content ~ mass)
      cs(3) = cs(3) * f                     ! LIQW
      cs(9) = cs(9) * f                     ! STORGE
      cs(11:10+nexlag) = cs(11:10+nexlag) * f   ! EXLAG
      cs(11+nexlag) = cs(11+nexlag) * f     ! SNDPT (keeps density)
    else                                    ! model bare, obs has snow
      cs = 0.0
      cs(1) = owe                           ! WE: all ice, no cold content
      cs(5) = owe                           ! ACCMAX
      cs(6) = owe                           ! SB
      cs(7) = 1.0                           ! SBAESC
      cs(8) = owe                           ! SBWS
      cs(11+nexlag) = 0.1 * owe / 0.2       ! SNDPT [cm] at density 0.2
    end if
  end if

  ! ---- 2. Areal extent: invert the depletion curve -------------------
  if (osc >= 0.0) then
    twe = cs(1) + cs(3)                     ! AESC19 uses WE+LIQW only
    if (twe > 0.0) then                     ! cover without snow: can't honor
      updated = .true.
      oc = min(max(osc, adc(1)), 1.0)       ! model floor is adc(1) (0.05)

      if (oc >= adc(11)) then               ! full cover
        ! effective areal index, as in AESC19 (AEADJ overrides when > 0)
        ai = min(cs(5), si)
        if (cs(10) > 0.0) ai = cs(10)
        ! only if model isn't already at 100% (TWE >= AI, or on the
        ! new-snow segment above SBWS)
        if (twe < ai .and. .not. (twe > cs(6) .and. twe >= cs(8))) then
          cs(10) = twe                      ! AEADJ: AI = TWE -> AESC = 1
          cs(6) = twe                       ! SB
          cs(7) = 1.0                       ! SBAESC
          cs(8) = twe                       ! SBWS
        end if
      else
        ! largest n with adc(n) <= oc, so adc(n+1) > oc (segment not flat)
        do n = 10, 1, -1
          if (adc(n) <= oc) exit
        end do
        r = (real(n-1) + (oc - adc(n)) / (adc(n+1) - adc(n))) / 10.0
        r = max(r, 1.0e-3)                  ! oc == adc(1): keep AI finite
        cs(10) = twe / r                    ! AEADJ (new areal index)
        cs(6) = twe                         ! SB:  put state on the curve
        cs(7) = oc                          ! SBAESC
        cs(8) = twe                         ! SBWS
      end if
    end if
  end if

  ! recompute the reported cover exactly as the model will see it
  if (updated .and. (cs(1) + cs(3) > 0.0)) then
    call aesc19(cs(1), cs(3), cs(5), cs(6), cs(7), cs(8), si, adc, cs(10), aesc)
  end if
end subroutine snow17_update