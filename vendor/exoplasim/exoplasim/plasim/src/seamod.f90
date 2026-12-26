      module seamod
      use pumamod
! Modified by the Vesper project, 2026-08-21 to 2026-08-26; see git history. GPL-2.0-or-later.
!     version identifier (date)
!
      character(len=80) :: version = '29.07.2004 by Larry'

!
!     namelist parameters
!
      integer :: ncpl_atmos_ice = 1     ! ice-atmosphere coupling timesteps
!
      real    :: albsea   = 0.069 ! albedo for free ocean
      real    :: albice   = 0.7   ! max. albedo for sea ice
      real    :: dz0sea   = 1.5E-5! roughness length sea
      real    :: dz0ice   = 0.001 !  "          "    ice
      real    :: drhssea  = 1.    ! wetness factor sea
      real    :: drhsice  = 1.    !  "         "   ice
      real    :: charnock = 0.018 ! Charnock coefficient, open-water z0

!     Sea-ice albedo ramp.
!
!     Upstream ramps the ice albedo with an absolute SLOPE, 0.025 per K below
!     273.0, clipped at the maximum. That slope is Earth's broadband span
!     albice - 0.5 = 0.25 divided by 10 K, so it only saturates where the span
!     is 0.25. With the endpoints re-weighted to this star's spectrum the two
!     bands have spans of 0.256 and 0.133, so band 2 saturated 4.7 K warmer
!     than band 1 for no reason to do with the modelled ice, and the whole ramp
!     was tied to 273.0, which is neither TMELT nor TFREEZE: at the melting
!     point it returned 0.004 BELOW its own declared minimum.
!
!     dicealbdt is the ramp WIDTH instead, so the ramp is fractional and both
!     bands saturate at the same temperature, and the warm end is anchored on
!     TMELT. This is the structure landmod already uses for snow and glacier
!     ice. 10.0 K is upstream's implied width at Earth's broadband span, so an
!     Earth configuration keeps the same saturation temperature.
      real    :: dicealbdt = 10.0 ! width of the sea-ice albedo ramp (K)
      real    :: albicemn  = 0.5  ! min. albedo for sea ice (non-spectral)
      
!
!     global arrays
!
!     surface definitions
!
      real :: dts(NHOR)            ! surface temperature (K)
      real :: dqs(NHOR)            ! surface humidity    (kg/kg)
      real :: dsst(NHOR)           ! sea surface temperature (K)
!
!     variables and arrays for ocean coupling
!
      integer :: naccua      = 0   ! counter for accumulation puma
!
      real :: csst(NHOR)     = 0.  ! sst (K)  (ocean -> puma)
      real :: cmld(NHOR)     = 0.  ! mixed-layer depth (m) (ocean -> puma)
      real :: cts(NHOR)      = 0.  ! surface temp (K)  (ice -> puma)
      real :: cicec(NHOR)    = 0.  ! sea ice compactness (ice ->puma)
      real :: ciced(NHOR)    = 0.  ! sea ice thickness  (ice -> puma)
      real :: csnow(NHOR)    = 0.  ! snow depth  (ice -> puma)
      real :: csmelt(NHOR)   = 0.  ! snow melt  (ice -> puma)
      real :: csndch(NHOR)   = 0.  ! snow depth change (ice -> puma)
!
!     accumulated fluxes  (puma -> ice)
!
      real :: cheata(NHOR)   = 0.  ! total heat flux (w/m2)
      real :: cpmea(NHOR)    = 0.  ! P-E (m/s)
      real :: cprsa(NHOR)    = 0.  ! snow precipitation (m/s)
      real :: croffa(NHOR)   = 0.  ! Runoff (m/s) (puma -> ocean)
      real :: ctauxa(NHOR)   = 0.  ! u-stress (pa)
      real :: ctauya(NHOR)   = 0.  ! v-stress (pa)
      real :: cust3a(NHOR)   = 0.  ! ustar**3 (m3/s3)
      real :: cshfla(NHOR)   = 0.  ! surface sens. heat flx (w/m2) (puma->ice)
      real :: cshdta(NHOR)   = 0.  ! deriv. of dshfl (w/(m2 s))(puma->ice)
      real :: clhfla(NHOR)   = 0.  ! surface latent heat flx (w/m2) (puma->ice)
      real :: clhdta(NHOR)   = 0.  ! deriv. of dlhfl (w/(m2 s))(puma->ice)
      real :: cswfla(NHOR)   = 0.  ! net solar radiation (w/m2) (puma -> ice)
      real :: clwfla(NHOR)   = 0.  ! surface thermal radiation (w/m2) (puma -> ice)
!

!     Threads instead of ranks: a thread owns what a rank owned.
!     Inert without -fopenmp, so the MPI and serial builds are unchanged.
!$omp threadprivate(albice,albicemn,albsea,charnock,cheata,cicec,ciced,clhdta,clhfla,clwfla,cmld,&
!$omp&  cpmea,cprsa,croffa,cshdta,cshfla,csmelt,csndch,csnow,csst,cswfla,ctauxa,ctauya,cts,cust3a,&
!$omp&  dicealbdt,dqs,drhsice,drhssea,dsst,dts,dz0ice,dz0sea,naccua,ncpl_atmos_ice,version)

      end module seamod

!     =================
!     SUBROUTINE SEAINI
!     =================

      subroutine seaini
      use seamod
!     rhosnow is the ONE declaration of the snow density, GRAV-8. landini runs
!     before seaini in surfini, so the value passed on is the one the namelist
!     set rather than the compiled default. TMELT is pumamod's and travels the
!     same way for the same reason: it is a planet_nl key, and icemod carried a
!     second compile-time copy of it that no configuration could reach.
!     snowdiff travels with it and for the same reason: it is landmod's ONE
!     declaration of the snow conductivity, derived there from rhosnow, and
!     icemod carried a second compile-time copy of the same number that no
!     configuration could reach. WORLD-A9S5.
      use landmod, only: rhosnow, snowdiff
!
      real :: zsicf(NHOR) = 0.
!     Implicitly SAVE, so one copy shared by the whole team.
!$omp threadprivate(zsicf)
!
      namelist/seamod_nl/albsea,albice,dz0sea,dz0ice,drhssea,drhsice       &
     &               ,ncpl_atmos_ice,charnock,doceanalb,dicealbmn,dicealbmx  &
     &               ,dicealbdt,albicemn
!
!     read namelist
!
      if(mypid == NROOT) then
         open(12,file=seamod_namelist)
         read(12,seamod_nl)
         write(nud,'(/,"*********************************************")')
         write(nud,'("* SEAMOD ",a34," *")') trim(version)
         write(nud,'("*********************************************")')
         write(nud,'("* Namelist SEAMOD_NL from <",a15,"> *")') &
               trim(seamod_namelist)
         write(nud,'("*********************************************")')
         write(nud,seamod_nl)
         close(12)
      end if
!
      call mpbcr(albsea)
      call mpbcr(albice)
      call mpbcr(dz0sea)
      call mpbcr(dz0ice)
      call mpbcr(drhssea)
      call mpbcr(drhsice)
      call mpbci(ncpl_atmos_ice)
      call mpbcr(charnock)
      call mpbcr(dicealbdt)
      call mpbcr(albicemn)
      call mpbcrn(doceanalb,2)
      call mpbcrn(dicealbmn,2)
      call mpbcrn(dicealbmx,2)
!
!     initialize ice (and ocean)
!
      call iceini(n_start_step,nrestart,noutput,m_days_per_year         &
     &     ,ngui,cts,csst,cmld,cicec,ciced,csnow,mtspd,day_24hr,deglat &
     &     ,rhosnow,snowdiff,TMELT                                     &
     &     ,icemod_namelist,oceanmod_namelist,ice_output,ocean_output)
!
!     set puma surface variables
!
      where(dls(:) < 0.5)
       dts(:)=cts(:)
       dicec(:)=cicec(:)
       diced(:)=ciced(:)
       dsnow(:)=csnow(:)
       dsst(:)=csst(:)
       dmld(:)=cmld(:)
       dt(:,NLEP)=dts(:)
       dqs(:)=dq(:,NLEP)
      endwhere
!
!     read coupling parameters if restart
!
      if (nrestart == 1) then
         if (mypid == NROOT) then
            call get_restart_integer('naccua',naccua)
         endif
         call mpbci(naccua)

         call mpgetgp('dts'   ,dts   ,NHOR,1)
         call mpgetgp('cheata',cheata,NHOR,1)
         call mpgetgp('cpmea' ,cpmea ,NHOR,1)
         call mpgetgp('cprsa' ,cprsa ,NHOR,1)
         call mpgetgp('croffa',croffa,NHOR,1)
         call mpgetgp('ctauxa',ctauxa,NHOR,1)
         call mpgetgp('ctauya',ctauya,NHOR,1)
         call mpgetgp('cust3a',cust3a,NHOR,1)
         call mpgetgp('cshfla',cshfla,NHOR,1)
         call mpgetgp('cshdta',cshdta,NHOR,1)
         call mpgetgp('clhfla',clhfla,NHOR,1)
         call mpgetgp('clhdta',clhdta,NHOR,1)
         call mpgetgp('cswfla',cswfla,NHOR,1)
         call mpgetgp('clwfla',clwfla,NHOR,1)
      else
!
      zsicf(:)=0.0
      where(dls(:) < 0.5)
!
!      Fractional sea-ice albedo ramp: 0 at the melting point, 1 at dicealbdt
!      below it, and the same fraction in both bands. See the dicealbdt block
!      in the module header.
!
       zsicf(:)=AMAX1(0.0,AMIN1(1.0,(TMELT-dts(:))/dicealbdt))
!     LIQUID, unconditionally, and that is the consistent choice rather than an
!     oversight. fluxmod's latent heat takes the ALV arm for every cell with
!     dls < 0.5 whatever its temperature -- the water under a partial ice cover
!     is still water and icemod owns the ice surface -- so a sea saturation that
!     switched on temperature would sit under a liquid latent heat. world-ako.
       dqs(:)  = rdbrv*ra1*EXP(ra2*(dt(:,NLEP)-TMELT)   &
     &          /ra4d(dt(:,NLEP),ra4))/psurf
       dqs(:)  = dqs(:)/(1.-(1./rdbrv-1.)*dqs(:))
       dq(:,NLEP) = dqs(:)
       drhs(:)=drhssea*(1.-dicec(:))+drhsice*dicec(:)
!
!     WHERE THE OPEN-WATER PART OF THIS SURVIVES, AND WHERE IT DOES NOT. OCN-7.
!     The doceanalb pair written here reaches the shortwave only with BOTH of
!     radmod's ocean zenith branches off, necham = necham6 = 0. Under either
!     branch -- ECHAM-3 by default -- radmod's upward loop replaces the
!     open-water part of dsalb with its own zenith fit and this pair survives
!     only on the sea-ice fraction. The band SPLIT of the pair is carried across
!     that replacement, since OCN-22, by radmod normalising the fit onto
!     doceanalb's own two-band ratio; the MAGNITUDE and its zenith dependence
!     are the fit's.
!
!     So a spatially varying ocean albedo installed HERE would be discarded
!     before the shortwave read it over open water. The term has to land inside
!     radmod's own expression. OCN-14 owns the water-leaving reflectance such a
!     term would need.
!
       dalb(:)=albsea*(1.-dicec(:))   &
     &         +dicec(:)*(albicemn+zsicf(:)*(albice-albicemn))
       dsalb(1,:)=doceanalb(1)*(1.-dicec(:))   &
     &         +dicec(:)*(dicealbmn(1)+zsicf(:)*(dicealbmx(1)-dicealbmn(1)))
       dsalb(2,:)=doceanalb(2)*(1.-dicec(:))   &
     &         +dicec(:)*(dicealbmn(2)+zsicf(:)*(dicealbmx(2)-dicealbmn(2)))
       dz0(:)=dz0sea*(1.-dicec(:))+dz0ice*dicec(:)
      endwhere
!
!     Inside the cold-start branch and not after it: on a restart seaini does
!     not set dsalb -- nothing does, dsalb is not a restart record -- so
!     rebuilding dalb from it there would overwrite the restored value with an
!     unset one. The first seastep of the run sets both.
!
      call seaalbarchive
      endif
!
      return
      end subroutine seaini

!     ===================
!     SUBROUTINE SEASTEP
!     ===================

      subroutine seastep
      use seamod
!
      real :: zz0(NHOR) = 0.
!     Implicitly SAVE, so one copy shared by the whole team.
!$omp threadprivate(zz0)
!
      real :: zsicf(NHOR) = 0.
!     Implicitly SAVE, so one copy shared by the whole team.
!$omp threadprivate(zsicf)
!
!     coupling to sea ice
!
!     a) accumulate fluxes
!
      where(dls(:) < 0.5)
       cheata(:)=dshfl(:)+dswfl(:,NLEP)+dlwfl(:,NLEP)+dlhfl(:)+cheata(:)
       cpmea(:)=dprl(:)+dprc(:)+devap(:)+cpmea(:)
       cprsa(:)=dprs(:)+cprsa(:)
       croffa(:)=drunoff(:)+croffa(:)
       ctauxa(:)=dtaux(:)+ctauxa(:)
       ctauya(:)=dtauy(:)+ctauya(:)
       cust3a(:)=dust3(:)+cust3a(:)
       cshfla(:)=dshfl(:)+cshfla(:)
       cshdta(:)=dshdt(:)+cshdta(:)
       clhfla(:)=dlhfl(:)+clhfla(:)
       clhdta(:)=dlhdt(:)+clhdta(:)
       cswfla(:)=dswfl(:,NLEP)+cswfla(:)
       clwfla(:)=dlwfl(:,NLEP)+clwfla(:)
      end where
      naccua=naccua+1
!
!     call for ice (and ocean)
!
      if (mod(nstep,ncpl_atmos_ice) == 0 .and. nkits==0) then
       where(dls(:) < 0.5)
        cheata(:)=cheata(:)/real(naccua)
        cpmea(:)=cpmea(:)/real(naccua)
        cprsa(:)=cprsa(:)/real(naccua)
        croffa(:)=croffa(:)/real(naccua)
        ctauxa(:)=ctauxa(:)/real(naccua)
        ctauya(:)=ctauya(:)/real(naccua)
        cust3a(:)=cust3a(:)/real(naccua)
        cshfla(:)=cshfla(:)/real(naccua)
        cshdta(:)=cshdta(:)/real(naccua)
        clhfla(:)=clhfla(:)/real(naccua)
        clhdta(:)=clhdta(:)/real(naccua)
        cswfla(:)=cswfla(:)/real(naccua)
        clwfla(:)=clwfla(:)/real(naccua)
       endwhere
!
       call icestep(cheata,cshfla,cshdta,clhfla,clhdta,clwfla,cswfla    &
     &             ,cpmea,croffa,cprsa,ctauxa,ctauya,cust3a,cts,cicec   &
     &             ,ciced,csnow,csmelt,csndch,csst,cmld)
!
       cheata(:)=0.
       cpmea(:)=0.
       cprsa(:)=0.
       croffa(:)=0.
       ctauxa(:)=0.
       ctauya(:)=0.
       cust3a(:)=0.
       cshfla(:)=0.
       cshdta(:)=0.
       clhfla(:)=0.
       clhdta(:)=0.
       cswfla(:)=0.
       clwfla(:)=0.
       naccua=0
!
!     set puma variable
!
       where (dls(:) < 0.5)
        dsst(:)  = csst(:)
        dts(:)   = cts(:)
        dmld(:)  = cmld(:)
        dicec(:) = cicec(:)
        diced(:) = ciced(:)
        dsnow(:) = csnow(:)
        dsmelt(:) = csmelt(:)
        dsndch(:) = csndch(:)
       endwhere
      endif
!
!     set dependent surface variables
!
      zsicf(:)=0.0
      where(dls(:) < 0.5)
       dt(:,NLEP)=dts(:)
!
!      Fractional sea-ice albedo ramp: 0 at the melting point, 1 at dicealbdt
!      below it, and the same fraction in both bands. See the dicealbdt block
!      in the module header.
!
       zsicf(:)=AMAX1(0.0,AMIN1(1.0,(TMELT-dts(:))/dicealbdt))
!     LIQUID, for the reason recorded at the sea-surface saturation above.
       dqs(:)=rdbrv*ra1*EXP(ra2*(dt(:,NLEP)-TMELT)                      &
     &       /ra4d(dt(:,NLEP),ra4))/dp(:)
       dqs(:)=dqs(:)/(1.-(1./rdbrv-1.)*dqs(:))
       dq(:,NLEP)=dqs(:)
       drhs(:)=1.
!
!     z0 after charnock
!
       zz0(:)=charnock*SQRT(dtaux(:)**2+dtauy(:)**2)*gascon*dt(:,NLEP)  &
     &       /(ga*dp(:))
       zz0(:)=AMAX1(zz0(:),dz0sea)
!
       drhs(:)=drhssea*(1.-dicec(:))+drhsice*dicec(:)
       dalb(:)=albsea*(1.-dicec(:))                                     &
     &           +dicec(:)*(albicemn+zsicf(:)*(albice-albicemn))
       dsalb(1,:)=doceanalb(1)*(1.-dicec(:))                            &
     &           +dicec(:)*(dicealbmn(1)+zsicf(:)*(dicealbmx(1)-dicealbmn(1)))
       dsalb(2,:)=doceanalb(2)*(1.-dicec(:))                            &
     &           +dicec(:)*(dicealbmn(2)+zsicf(:)*(dicealbmx(2)-dicealbmn(2)))
       dz0(:)=zz0(:)*(1.-dicec(:))+dz0ice*dicec(:)
      endwhere
!
      call seaalbarchive
!
      return
      end subroutine seastep

!     ==========================
!     SUBROUTINE SEAALBARCHIVE
!     ==========================

      subroutine seaalbarchive
      use seamod
      use radmod, only: nstartemp, zsolars
!
!     Archive the albedo the radiation actually used.
!
!     At nstartemp = 1 the shortwave reads dsalb and nothing else, and radmod
!     writes the flux-weighted combination of the two bands into dalb as the
!     diagnostic of what it used. radstep runs BEFORE surfstep, so seastep has
!     just overwritten that diagnostic with albsea and albice, which are Earth
!     broadband and which seaini never re-derives from the spectrum. dalb is
!     what outmod accumulates and writes as code 175.
!
!     Exact over the ice fraction, where radmod leaves dsalb alone. Over the
!     open-water fraction radmod additionally substitutes the ECHAM-3
!     zenith-angle direct-beam albedo when necham = 1, which this diagnostic
!     does not carry, so 175 there is the flux-weighted doceanalb rather than
!     the zenith-corrected value. At nstartemp = 0 the shortwave reads dalb
!     itself and the value set above is the one it will use.
!
      if (nstartemp == 1) then
       where(dls(:) < 0.5)                                              &
     &  dalb(:)=zsolars(1)*dsalb(1,:)+zsolars(2)*dsalb(2,:)
      endif
!
      return
      end subroutine seaalbarchive

!     ===================
!     SUBROUTINE SEASTOP
!     ===================

      subroutine seastop
      use seamod
!
!     finalize ice (and ocean)
!
      call icestop
!
!     write restart file
!
      if (mypid == NROOT) then
         call put_restart_integer('naccua',naccua)
      endif

      call mpputgp('dts'   ,dts   ,NHOR,1)
      call mpputgp('cheata',cheata,NHOR,1)
      call mpputgp('cpmea' ,cpmea ,NHOR,1)
      call mpputgp('cprsa' ,cprsa ,NHOR,1)
      call mpputgp('croffa',croffa,NHOR,1)
      call mpputgp('ctauxa',ctauxa,NHOR,1)
      call mpputgp('ctauya',ctauya,NHOR,1)
      call mpputgp('cust3a',cust3a,NHOR,1)
      call mpputgp('cshfla',cshfla,NHOR,1)
      call mpputgp('cshdta',cshdta,NHOR,1)
      call mpputgp('clhfla',clhfla,NHOR,1)
      call mpputgp('clhdta',clhdta,NHOR,1)
      call mpputgp('cswfla',cswfla,NHOR,1)
      call mpputgp('clwfla',clwfla,NHOR,1)

      return
      end subroutine seastop
