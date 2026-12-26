      module rainmod
      use pumamod
! Modified by the Vesper project, 2026-08-21 to 2026-08-27; see git history. GPL-2.0-or-later.
!     EVERY TETENS EXPONENT IN THIS FILE IS CLAMPED TO +-80, and the clamp
!     cannot change an answer. Saturation mixing ratio is
!
!         zqs = rdbrv*ra1s(T)*exp(ra2s(T)*(T-TMELT)/ra4d(T,ra4s(T))) / (dp*sigma)
!
!     and every one of the eighteen places that evaluates it caps the result
!     on the next line with AMIN1(zqs,rdbrv): the model already declares that
!     the mixing ratio cannot exceed rdbrv. Since dp*sigma is at most about
!     1e5 Pa and ra1 is 610.78, the cap already binds once the exponent passes
!     about +5, so clamping at +80 -- where exp is 5.5e34 -- lands far inside
!     the region the cap was going to flatten anyway. Below, exp(-80) is 2e-35
!     and the ratio is zero to every digit the model keeps.
!
!     What the clamp removes is a trap, not a value. T here is not always a
!     grid temperature: kuo iterates a PARCEL temperature by Newton steps on
!     this same formula, with no bound of its own and no convergence test, and
!     a parcel that is not converging can carry T towards the formula's pole.
!     The exponent then runs away and exp() overflows, which the production
!     profile's -ffpe-trap turns into SIGFPE -- observed at both the ztnew site
!     and the zte site in one timestep. world-bhs.
!
!     THE CLAMP DOES NOT REACH THE POLE ITSELF, and that is why every divisor
!     in this file goes through ra4d rather than being written out. Clamping
!     the exponent bounds exp(); it does not bound the division that forms the
!     exponent, and a divisor at zero or at a denormal traps on -ffpe-trap=zero
!     or =overflow before the clamp is ever applied. ra4d floors the divisor at
!     1 K, which for the ice pole is a parcel below 8.65 K and for the liquid
!     pole one below 36.86 K, and drives the exponent to about -4700 rather
!     than through a singularity. plasimmod.f90 carries the argument that the
!     floor cannot change a value the model keeps. world-6tp.
!
!     version identifier (date)
!
      character(len=80) :: version = '11.07.2010 by Larry'
!
!     namelist parameter:
!

      integer :: kbeta    = 1 ! switch for beta in kuo (1/0=yes/no, 2=expl.)
      integer :: nprl     = 1 ! switch for large scale precip (1/0=yes/no)
      integer :: nprc     = 1 ! switch for large convective precip (1/0=yes/no)
      integer :: nclouds  = 1 ! switch for cloud generation (1/0=yes/no)
      integer :: ndca     = 1 ! switch for dry convec. adjustment (1/0=yes/no)
      integer :: ncsurf   = 1 ! switch for conv. starts at surface (1/0=yes/no)
      integer :: nmoment  = 0 ! switch for momentum mixing (1/0=yes/no)
      integer :: nshallow = 1 ! switch for shallow convection (1/0=yes/no)
      integer :: nstorain = 0 ! switch for stochastic rain (1/0=yes/no)
      integer :: nevapprec= 1 ! switch for evaporation of precip.(1/0=yes/no)
      integer :: nbeta    = 3 ! exp. to compute beta
!
      real :: rhbeta   =  0.  ! critical humidity (comp. of beta)
      real :: rbeta    =  0.  ! beta if kbeta=2 (sensitivity tests)
      real :: clwcrit1 = -0.1 ! 1st critical vertical velocity for clouds
      real :: clwcrit2 =  0.0 ! 2nd critical vertical velocity for clouds
                              ! not active if clwcrit1 < clwcrit2
      real :: pdeep   =999999.! pressure to destinguish deep and shallow con. 
      real :: pdeepth = 70000.! pressure threshold for shallow con. 
      real :: rkshallow = 10. ! diffusivity for shallow convection (m*m/s)
!
!     THE PRECIPITATION RE-EVAPORATION FRACTION, and it is one number at every
!     rung. Upstream set it to 0.007 when NTRU==42 .and. NLEV==10 and left it at
!     0.01 otherwise, which is a 43 per cent step in a precipitation constant
!     taken on a rung change, with no derivation on either side.
!
!     IT CANNOT BE A TRUNCATION EFFECT. gamma is applied as
!     gamma*(qsat-q)*dsigma/deltsec2 at the four sites below, so it is the
!     FRACTION of the sub-saturation deficit a falling hydrometeor evaporates
!     PER TIMESTEP and carries no time unit: what it is worth depends on the
!     step length and not on the truncation. This project gives T21 and T42 the
!     same step, so the override could not have been compensating one. The
!     branch is gone rather than re-keyed, because a constant that moves when
!     the rung moves makes every cross-rung comparison carry a physics change it
!     did not ask for. gamma is in rainmod_nl, so a run that wants a different
!     value declares it.
!
!     WHAT IT SHOULD BE IS DERIVABLE AND IT IS NOT A CONSTANT. Kessler (1969),
!     10.1007/978-1-935704-36-2, gives the rain evaporation rate for a
!     Marshall-Palmer distribution as dM/dt = k3 * N0^(7/20) * m * M^(13/20) in
!     g m-3 s-1, with k3 = 1.93e-6 his tabulated evaporation coefficient, N0 the
!     distribution intercept (1e7 m-4, so N0^(7/20) = 282), m the saturation
!     deficit in g/m3 and M the rain water content in g/m3. That is his table 4.
!
!     Put beside the form actually applied below. The four sites evaporate
!     gamma*(qsat-q)*dsigma/deltsec2, which per unit area is
!     gamma * deficit * dz / deltsec2 once dsigma*ps/ga is written as the layer's
!     air mass. Kessler's rate over the same layer is k3*N0^(7/20)*deficit*M^0.65
!     * dz. THE LAYER DEPTH CANCELS, and what is left is
!
!         gamma = 5.44e-4 * M^0.65 * deltsec2       (M in g/m3)
!
!     with M = P/V, P the layer's precipitation flux and V the mean
!     volume-weighted fall speed, Kessler's 38.8*N0^(-1/8)*M^(1/8) = 5.17*M^0.125
!     m/s. So gamma is proportional to the timestep, which the note above already
!     inferred from the form, and it goes as P^0.578, which nothing here carries
!     at all.
!
!     AND IT CARRIES GRAVITY. A raindrop's terminal speed goes as sqrt(ga), so V
!     rises by sqrt(12.81/9.80665) = 1.143 here, M = P/V falls, and gamma goes as
!     ga^(-0.289): 0.926 of its Earth value at the same precipitation flux. That
!     is small, and it is the least of the disagreement.
!
!     THE MAGNITUDE, stated PER UNIT OF deltsec2 so that it does not move with
!     the timestep. gamma is linear in deltsec2 -- the form above says so -- and
!     an earlier version of this comment stated it at a step this project had
!     stopped running, which left all three magnitudes two thirds of what the
!     model integrates. gamma/deltsec2 is 9.9e-6 s-1 at 0.5 mm/day of
!     precipitation, 2.8e-5 s-1 at 3 mm/day and 5.6e-5 s-1 at 10 mm/day.
!     deltsec2 is twice the model timestep, and the timestep is
!     config/planet.yaml's `timestep_minutes`, which is the only place this
!     project declares one; at the step declared there the derived gamma spans
!     roughly 0.05 to 0.3 across that range of rates. The declared 0.01 is the
!     Kessler value at a precipitation rate two orders below a global-mean one,
!     and it is below the whole of that span at every step on the escalation
!     route. Using a grid-mean flux understates M and therefore understates
!     gamma, so those figures are floors.
!
!     THE DERIVED FORM IS WHAT THE FOUR SITES NOW INTEGRATE. Substituting
!     M = P/V and Kessler's own fall speed into the expression above collapses
!     the two exponents into one, which is the form actually evaluated:
!
!         gamma = gamevap * (P/zvcoef)**GAMPEXP * deltsec2
!
!     with P the layer's precipitation flux in g m-2 s-1, GAMPEXP = 13/20 * 8/9
!     = 0.577778, gamevap = k3*N0^(7/20) = 5.4395e-4 and zvcoef the fall-speed
!     coefficient 5.17*sqrt(ga/9.80665) m/s, derived in rainini so that the drop
!     terminal speed carries THIS world's gravity. The four sites read P from
!     zprl, zprc, zprsl and zprsc, which they already hold, through
!     P = zpr*dp/ga*1000 -- the same conversion mkrain's own output line uses,
!     read in the opposite direction.
!
!     GAMMA IS THE OVERRIDE AND NOT THE VALUE. Negative (the default) integrates
!     the derived form per cell and per level. A POSITIVE value is used as a
!     literal constant at every cell and every step, which is what upstream did,
!     and is how the control arm of the matched pair that measures this change is
!     declared: gamma = 0.01 in rainmod_nl. The sentinel follows clwhsc below,
!     which derives from gascon and ga on the same rule.
!
!     WHAT THE FORM DOES NOT COVER, and it is declared rather than hidden. The
!     two SNOW sites (zprsl, zprsc) evaluate the same rain expression, because
!     Kessler supplies a Marshall-Palmer drop distribution and no snow analogue:
!     a snowflake's fall speed and ventilation are not this paper's. That is not
!     a regression -- the constant applied one number to all four sites and
!     carried no flux dependence at any of them -- but the snow limb is a rain
!     form and a snow-specific distribution would replace it. Kessler's own
!     three caveats travel with all four: the single-drop fit is good to about
!     40 per cent, a constant N0 misrepresents evaporation because the process
!     depletes small drops preferentially, and the rate is for standard air
!     density with no altitude variation.
      real :: gamma   = -1.0  ! <0: derive per cell from Kessler (default).
                              ! >0: use as a literal constant fraction of the
                              ! sub-saturation deficit per timestep
      real :: gamevap = 5.4395E-4 ! Kessler k3*N0^(7/20), (g/m3)^-0.65 s-1
      real :: zvcoef  = 0.0   ! drop fall-speed coefficient, set by rainini
!     13/20 from Kessler's M exponent and 8/9 from inverting M = P/V against
!     V proportional to M^(1/8). Not a fitted number and not a namelist key.
      real, parameter :: GAMPEXP = 13./20.*8./9.
!     Earth surface gravity, the acceleration Kessler's tabulated fall speed
!     was measured under. Only ever a RATIO against this world's ga.
      real, parameter :: GAMGAE  = 9.80665

!
!     THE TWO CCM3 CLOUD-WATER CONSTANTS, which were bare literals in mkclouds
!     with no namelist route and no unit. Kiehl et al. (1996) pp. 49-50 give the
!     diagnostic in-cloud liquid water as ql(z) = ql0 exp(-z/hl) with
!     hl = 700 ln(1 + PW), PW the precipitable water in kg/m2 and hl in metres.
!
!     hl IS A LENGTH AND THE 700 IS THE ONLY TERM IN mkclouds WITH NO ga IN IT.
!     The mid-layer heights it is measured against are built hypsometrically as
!     -dt*gascon/ga*ALOG(...), so they scale as 1/g, and dqvi already carries
!     1/g; leaving the coefficient at Earth's value distributes the cloud water
!     over a profile inconsistent with the heights beside it. Liquid water
!     tracks vapour and vapour's geometric scale height is gascon*T/ga, so the
!     coefficient scales with (gascon/ga) over Earth's own. clwhsc below zero
!     means DERIVE it that way, which is the default and which reproduces 700
!     exactly at Earth's gascon and ga; a positive value overrides and is used
!     as it stands, in metres.
!
!     clwref is rho_l0, the reference in-cloud liquid water density in kg/m3. It
!     is a condensate concentration set by microphysics and carries no gravity
!     dependence, so it is exposed at CCM3's own value rather than scaled.
!
!     NEITHER CCM3 SOURCE GIVES A RANGE. Kiehl et al. (1998) Eq. 3 and the
!     technical note's Eq. 4.a.11 both state it as one number with no
!     uncertainty and no sensitivity, and the note (p. 49) says the profile it
!     anchors was ANALYTICALLY PRESCRIBED for CCM2 rather than measured. There
!     is therefore no bracket to inherit. The bracket that gets run as arms is
!     in exoplasim/notes/cloud-water-reference.md, sourced from in-cloud liquid
!     water observations, which is a different kind of quantity from the value
!     and is labelled as such there. world-8h6.
!
!     WHAT CONSUMES dql IS NOT CCM3'S OPTICS. CCM3 puts the layer cloud water
!     path into Slingo (1989) delta-Eddington, where extinction optical depth is
!     LINEAR in the path and carries a droplet effective radius; radmod's swr is
!     Stephens (1978) Eqs. (10a) and (10b), one broadband optical depth per
!     shortwave band, and no effective radius is carried explicitly anywhere in
!     this model. The two curve differently in the path -- each Stephens fit is
!     super-linear from 10 to about 30 g/m2 and sub-linear above it, and radmod
!     continues it linearly below 10 g/m2 at the effective radius the fit
!     implies there -- so whatever cloud water path rho_l0 was chosen to
!     deliver, the optical depth it delivers HERE is not the one it delivered
!     in CCM3. CCM3
!     also splits the condensate into liquid and ice by temperature and this
!     model does not. The LONGWAVE side does match: radmod's
!     1-dcc*(1-exp(-1.66*acllwr*CWP)) is CCM3 Eq. 12-13 exactly, at acllwr
!     rather than CCM3's own absorption coefficient. So does the vertical
!     distribution, to within the difference between evaluating rho_l at the
!     mid-layer height and CCM3's analytic layer integral (Eq. 4.a.14), which is
!     under 1.3 per cent wherever the layer carries more than 3 g/m2.
      real :: clwhsc = -1.0    ! cloud water e-folding length coefficient, m per
                               ! ln(1+kg/m2); < 0 = derive from gascon and ga
      real :: clwref = 0.00021 ! reference in-cloud liquid water density (kg/m3)
      real :: rcritmod = 1.0   ! Modifier for cloud critical relative humidity
      real :: rcritslope = 0.0 !By-level modifier for changing cloud height bias
!
!     THE SUBGRID HUMIDITY WIDTH, and it is the one NLAT term in the cloud
!     scheme. rcrit is the cell-mean relative humidity at which stratiform cloud
!     starts, so what it encodes is the WIDTH of the humidity distribution
!     inside the cell: cloud begins when the moist tail of that distribution
!     reaches saturation, which puts the onset a distance proportional to the
!     width below saturation. The quantity with a resolution dependence is
!     therefore (1 - rcrit) and never rcrit itself.
!
!     THE SCALING IS DERIVED AND NOT FITTED. Specific humidity is a passive
!     scalar, and in the inertial-convective subrange its variance across a
!     separation L follows Kolmogorov-Obukhov-Corrsin, <s'^2> proportional to
!     L^(2/3). The standard deviation therefore goes as L^(1/3), and a cell's
!     width is its grid spacing, which on a Gaussian grid goes as 1/NLAT. So
!
!         (1 - rcrit) proportional to NLAT^(-1/3)
!
!     and the model integrates it as
!
!         1 - rcrit(jlev) = (1 - rcrit_T21(jlev)) * (RCNLATREF/NLAT)^(1/3)
!
!     WHY THE WIDTH AND NOT rcritmod. rcritmod multiplies rcrit, and a
!     multiplicative modifier cannot express this: at the top and bottom levels
!     the sigma limb already puts rcrit near 0.95, and the factor that gives the
!     right floor at T85 drives those levels past 1.0, where (rh-rcrit)/(1-rcrit)
!     divides by zero. Scaling the width is exact at every level and bounded
!     below 1 by construction. rcritmod and rcritslope keep their own meanings
!     and apply on top.
!
!     THE ANCHOR IS PRESERVED, WHICH IS WHY T21 DOES NOT MOVE. RCNLATREF is 32,
!     the T21 NLAT the 0.85 floor was fitted at, so the factor is exactly 1 there
!     and every T21 answer is unchanged. It is 1.036 at T42 and 1.065 at T85 on
!     the floor, taking rcrit from 0.85 to 0.881 and 0.906: cloud starts later in
!     a smaller cell, which is the direction the argument requires.
!
!     WHAT IS STILL A FIT. The 0.85 anchor itself is irreducible and no paper can
!     supply it -- a subgrid width is a property of the mesh, not of this world.
!     What changes is that the fit is now a DECLARED FUNCTION OF THE GRID and can
!     be tested against the grid: a ladder sweep that holds everything else fixed
!     has a prediction to fail. rcritwidth is the handle that sweep turns.
!     world-o12h.
      real :: rcritwidth = -1.0 ! <0: derive from NLAT (default). >0: use as the
                                ! subgrid humidity width factor directly
      integer, parameter :: RCNLATREF = 32   ! NLAT the 0.85 floor is anchored at
      real, parameter :: RCRITREF = 0.85     ! that anchor's floor
      real :: rcrit(NLEV)    ! critical relative hum. for non conv. clouds

!
!     global scalras
!

      real :: clwfac    = 0. ! smothing for cloud suppression
      real :: time4rain = 0. ! CPU time needed for rainmod
      real :: time4prl  = 0. ! CPU time spent for large scale precip
      real :: time4prc  = 0. ! CPU time spent for convective precip
      real :: time4dca  = 0. ! CPU time spent dry convection
      real :: time4cl   = 0. ! CPU time spent for cloud formation

!
!     global arrays
!

      integer :: icclev(NHOR,NLEV)  ! flag for convective cloud layer
      integer :: icctot(NHOR)       ! total convective cloud layers
!
!     note: the following snow/rain will be only dq/dt*dsigma (units!)
!
      real :: dprcl(NHOR,NLEV)      ! convective rain for each level
      real :: dprll(NHOR,NLEV)      ! large scale rain for each level
      real :: dprscl(NHOR,NLEV)     ! convective snow for each level
      real :: dprsll(NHOR,NLEV)     ! large scale snow for each level
!

!     Threads instead of ranks: a thread owns what a rank owned.
!     Inert without -fopenmp, so the MPI and serial builds are unchanged.
!$omp threadprivate(clwcrit1,clwcrit2,clwfac,dprcl,dprll,dprscl,dprsll,gamma,gamevap,zvcoef,icclev,icctot,kbeta,&
!$omp&  nbeta,nclouds,ncsurf,ndca,nevapprec,nmoment,nprc,nprl,nshallow,nstorain,pdeep,pdeepth,rbeta,&
!$omp&  clwhsc,clwref,rcrit,rcritmod,rcritslope,rcritwidth,rhbeta,rkshallow,time4cl,time4dca,time4prc,&
!$omp&  time4prl,time4rain,&
!$omp&  version)

      end module rainmod

!     ==================
!     SUBROUTINE RAININI
!     ==================

      subroutine rainini
      use rainmod
!
      namelist/rainmod_nl/kbeta,nprl,nprc,ndca,ncsurf,nmoment,nshallow  &
     &       ,nstorain,rcrit,clwcrit1,clwcrit2,pdeep,rkshallow,gamma    &
     &       ,gamevap                                                   &
     &       ,nclouds,pdeepth,nevapprec,nbeta,rhbeta,rbeta,rcritmod,rcritslope      &
     &       ,rcritwidth                                               &
     &       ,clwhsc,clwref
!
!     SHALLOW CONVECTION IS ON AT EVERY TRUNCATION AND EVERY LAYER COUNT.
!     Upstream cleared nshallow when NTRU==21 .and. NLEV==5. It is gone because
!     no rung is a special case: a switch that changes with the grid makes every
!     cross-rung comparison carry a physics change it did not ask for, which is
!     the argument gamma above already carries.
!
!     THIS IS NOT A NO-OP AT FIVE LAYERS. Nothing writes NSHALLOW in a normal
!     run -- the Python API has no such parameter and run_exoplasim.py sets it
!     only inside its dynamics-only diagnostic, which zeroes the physics
!     wholesale -- so a caller compiling T21 with NLEV 5 now integrates the
!     module default of 1 above, with shallow convection ON where upstream
!     turned it off. Such a caller declares NSHALLOW = 0 in rainmod_nl if it
!     wants upstream's behaviour; the key has always been there. No
!     configuration this project builds is affected: config/planet.yaml declares
!     ten layers, NLEV is a compiled parameter, and every entry in
!     rebuild_binaries.py's MATRIX is ten. world-677x.
!
!     THE CRITICAL RELATIVE HUMIDITY. The T21-anchored profile is built first
!     and then narrowed by the subgrid width factor, which is where this
!     scheme's NLAT dependence lives; the declaration of rcritwidth above
!     carries the derivation. The sigma limb is unchanged and the floor is
!     RCRITREF rather than a bare literal so the anchor is named once.
      rcrit(:)=MAX(RCRITREF,MAX(sigma(:),1.-sigma(:)))
!
      if(mypid==NROOT) then
         open(11,file=rainmod_namelist)
         read(11,rainmod_nl)
         close(11)
         write(nud,'(/," ***********************************************")')
         write(nud,'(" * RAINMOD ",a35," *")') trim(version)
         write(nud,'(" ***********************************************")')
         write(nud,'(" * Namelist RAINMOD_NL from <rainmod_namelist> *")')
         write(nud,'(" ***********************************************")')
         write(nud,rainmod_nl)
         
!        The subgrid width narrows (1-rcrit) before rcritmod and rcritslope act,
!        so the two keys keep meaning what they meant and the grid term is
!        applied once. Derived from NLAT unless the namelist gave a positive
!        factor. At NLAT = RCNLATREF this is exactly 1 and nothing moves.
         if(rcritwidth < 0.)                                            &
     &      rcritwidth = (float(RCNLATREF)/float(NLAT))**(1./3.)
         write(nud,*) 'subgrid humidity width factor ',rcritwidth
!        THE UNIT FACTOR IS SKIPPED RATHER THAN APPLIED, so that a rung at the
!        anchor is bit-identical and not merely equal to rounding. 1-(1-x) is
!        not an identity in floating point for every x, and rcrit's sigma limb
!        supplies values this file does not choose. At NLAT = RCNLATREF the
!        factor is exactly 1 and the transform is a no-op by construction, which
!        is what makes "T21 must not move" a check that can fail.
         if(rcritwidth /= 1.) then
          do jlev=1,NLEV
             rcrit(jlev) = 1. - (1.-rcrit(jlev))*rcritwidth
          enddo
         endif
         do jlev=1,NLEV
            rcrit(jlev) = rcrit(jlev)*rcritmod*(1-2*rcritslope*(float(NLEV)/2-jlev)/(float(NLEV)))
         enddo
      endif
!
!     broadcast namelist parameter
!
      call mpbci(kbeta)
      call mpbci(nprl)
      call mpbci(nprc)
      call mpbci(nclouds)
      call mpbci(ndca)
      call mpbci(ncsurf)
      call mpbci(nmoment)
      call mpbci(nshallow)
      call mpbci(nstorain)
      call mpbci(nevapprec)
      call mpbci(nbeta)
      call mpbcr(rbeta)
      call mpbcr(rhbeta)
      call mpbcr(clwcrit1)
      call mpbcr(clwcrit2)
      call mpbcr(pdeep)
      call mpbcr(pdeepth)
      call mpbcr(rkshallow)
      call mpbcr(gamma)
      call mpbcr(gamevap)
      call mpbcr(clwhsc)
      call mpbcr(clwref)
      call mpbcrn(rcrit,NLEV)
      call mpbcr(rcritwidth)
!
!     CCM3 cloud-water e-folding length coefficient. Derived from this planet's
!     own gascon and ga unless the namelist gave a positive value, so the
!     coefficient and the heights it is measured against carry the same gravity.
!     At Earth's 287.0 and 9.80665 this returns 700.0 to rounding.
!
      if(clwhsc < 0.) clwhsc = 700.*(gascon/ga)/(287.0/9.80665)
      if(mypid==NROOT) then
       write(nud,*) 'cloud water e-folding length coefficient (m) ',clwhsc
      endif
!
!     PRECIPITATION RE-EVAPORATION: the drop fall-speed coefficient, and it is
!     the whole of what this world's gravity changes in the derived gamma.
!     Kessler's mean volume-weighted fall speed is 38.8*N0^(-1/8)*M^(1/8) =
!     5.17*M^(1/8) m/s at Earth's gravity; a drop's terminal speed goes as
!     sqrt(ga), so the coefficient is scaled once here rather than at every
!     gridpoint and every level. Larger ga means faster drops, less rain water
!     held per unit flux, and a SMALLER evaporated fraction: gamma carries
!     ga^(-0.2889), which is 0.926 of its Earth value here.
      zvcoef = 5.17*SQRT(ga/GAMGAE)
      if(mypid==NROOT) then
       if(gamma > 0.) then
        write(nud,*) 'precip re-evaporation: CONSTANT gamma ',gamma
       else
        write(nud,*) 'precip re-evaporation: derived, fall-speed coeff ',zvcoef
       endif
      endif
!
!     smoothing factor for cloud suppression
!
      if(clwcrit1 > clwcrit2) then
       clwfac=1./(clwcrit1-clwcrit2)
      elseif(clwcrit1 < clwcrit2) then
       clwfac=-1.
      else
       clwfac=1.
      endif
!
      return
      end subroutine rainini

!     ===================
!     SUBROUTINE RAINSTEP
!     ===================

      subroutine rainstep
      use rainmod
!
!**   performance estimate
!
      if(ntime==1) call mksecond(zsec,0.)
!
!
!**   0) preset precipitation
!

      dprl(:)=0.
      dprc(:)=0.
      dprs(:)=0.

!
!**   1) transfer adiabatic q-tendencies to grid point space
!        (needed for kuo scheme)
!

      if(nprc == 1) call mkdqtgp

!
!**   2) kuo convection
!

      if(ntime ==1) call mksecond(zsec1,0.)

      if(nprc == 1) call kuo
     
      if(ntime ==1) then
       call mksecond(zsec1,zsec1)
       time4prc=time4prc+zsec1
      endif

!
!**   3) dry convective adjustment
!

      if(ntime ==1) call mksecond(zsec1,0.)
      if(ndca == 1) call mkdca
      if(ntime ==1) then
       call mksecond(zsec1,zsec1)
       time4dca=time4dca+zsec1
      endif

!
!**   4) large scale precipitation
!

      if(ntime ==1) call mksecond(zsec1,0.)
      if(nprl == 1) call mklsp
      if(ntime ==1) then
       call mksecond(zsec1,zsec1)
       time4prl=time4prl+zsec1
      endif
  
!
!*    rain and snow
!

      call mkrain

!
!**   5) diagnose cloud cover
!

      if(ntime ==1) call mksecond(zsec1,0.)
      if(nclouds ==1) call mkclouds
      if(ntime ==1) then
       call mksecond(zsec1,zsec1)
       time4cl=time4cl+zsec1
       call mksecond(zsec,zsec)
       time4rain=time4rain+zsec
      endif
!
      return
      end subroutine rainstep

!     ===================
!     SUBROUTINE RAINSTOP
!     ===================

      subroutine rainstop
      use rainmod
!
      if(mypid == NROOT .and. ntime == 1) then
       write(nud,*)'*********************************************'
       write(nud,*)' CPU usage in RAINSTEP (ROOT process only):  '
       write(nud,*)'    All routines   : ',time4rain,' s'
       write(nud,*)'    Large scale p  : ',time4prl,' s'
       write(nud,*)'    Convective p   : ',time4prc,' s'
       write(nud,*)'    Cloud formation: ',time4cl,' s'
       write(nud,*)'    Dry convection : ',time4dca,' s'
       write(nud,*)'*********************************************'
      endif
!
      return
      end subroutine rainstop


!     ==================
!     SUBROUTINE MKDQTGP
!     ==================

      subroutine mkdqtgp
      use rainmod
#ifdef OMPSHARED
      use shtnsmod, only: sh_sp2gp
#endif
!
      real zsqt(NESP,NLEV)
!
      if (nqspec == 1) then
         call mpgallsp(zsqt,sqt,NLEV)
#ifdef OMPSHARED
         if (nshtns == 1) then
!$omp barrier
            call sh_sp2gp(zsqt, dqt_g, NLEV)
!$omp barrier
         else
         call sp2fl(zsqt,dqt,NLEV)
         call fc2gp(dqt,NLON,NLPP*NLEV)
         endif
#else
         call sp2fl(zsqt,dqt,NLEV)
         call fc2gp(dqt,NLON,NLPP*NLEV)
#endif
!
         do jlev=1,NLEV
          dqt(:,jlev)=dqt(:,jlev)*psurf*ww/dp(:)
         enddo
      endif
!
      return
      end subroutine mkdqtgp

!     ==========================
!     SUBROUTINE GET_RANDOM_ROOT
!     ==========================

      subroutine get_random_root(pnoise,n)
      use pumamod
      real :: pnoise(n)
      real :: znoise(n * nproc)

      if (mypid == NROOT) then
         do j = 1 , n * nproc
            call random_number(znoise(j))
         enddo
      endif
      call mpscrn(znoise,n)
      pnoise(:) = znoise(1:n)
      return
      end subroutine get_random_root
         
      
!     ================
!     SUBROUTINE MKLSP
!     ================

      subroutine mklsp
      use rainmod
!
!     local arrays
!

      real zq(NHOR)          ! preliminary q at t+dt
      real zt(NHOR)          ! preliminary t at t+dt
      real zqn(NHOR)         ! q after condensation
      real ztn(NHOR)         ! t after condensation
      real zdqdt(NHOR)       ! local q-tendency
      real zdtdt(NHOR)       ! local t-tendency
      real zqsat(NHOR)       ! saturation humidity
      real zlcpe(NHOR)       ! L/CP
      real zcor(NHOR)        ! correction term for saturation humidity
      real zqsto(NHOR)       ! saturation humidity lowered by stochastic
      real zrand(100)        ! array for random numbers
!
!     allocatable arrys for dbug diagnostic
!
      real, allocatable :: zprf1(:)
      real, allocatable :: zprf2(:)
      real, allocatable :: zprf3(:)
      real, allocatable :: zprf4(:)
      real, allocatable :: zprf5(:)
      real, allocatable :: zprf6(:)
      real, allocatable :: zprf7(:)

      if(nenergy > 0) then
       denergy(:,11)=0.
       denergy(:,15)=0.
      endif
      if(nener3d > 0) then
       dener3d(:,:,11)=0.
       dener3d(:,:,15)=0.
      endif
!
!*    initialize
!
      dprll(:,:)=0.
      dprsll(:,:)=0.

!
!*    make condensation
!

      do jlev=1,NLEV

!
!     preset tendencies
!

       zdqdt(:)=0.
       zdtdt(:)=0.

!
!     compute preliminary t and q at t+dt
!

       zq(:)=dq(:,jlev)+dqdt(:,jlev)*deltsec2
       zt(:)=dt(:,jlev)+dtdt(:,jlev)*deltsec2
!
!      THE CONDENSED STATE IS PRESET ON EVERY LANE. ztn and zqn are automatic
!      locals with no initialiser and were written only inside
!      `where(zq(:) > zqsto(:))`, where they are also read -- ztn by the Tetens
!      exponent and by ra4d, zqn by the second iteration's tendency. A `where`
!      masks the ASSIGNMENT and not the evaluation, so on a lane that is not
!      supersaturated the saturation humidity was being formed from whatever
!      the stack held, and the declared -ffpe-trap turns that into SIGFPE.
!      world-d016's class, the same mechanism as world-bhs.
!
!      THE PRESET IS INERT ON THE LANES THE MASK KEEPS. On a supersaturated
!      lane both are assigned from zt and zq at the head of the block before
!      anything reads them, and every consumer of either is inside that same
!      block. The values chosen are the unchanged state, which is what a lane
!      the mask discards holds: no condensation means ztn = zt and zqn = zq.
       ztn(:)=zt(:)
       zqn(:)=zq(:)

!
!*    set l/cp
!

       zlcpe(:)=ALV/(acpd*(1.+ADV*dq(:,jlev)))

!
!     saturation humidity
!

       zqsat(:)=rdbrv*ra1s(zt(:))*exp(min(80.,max(-80.,ra2s(zt(:))*(zt(:)-TMELT)/ra4d(zt(:),ra4s(zt(:))))))            &
     &         /(dp(:)*sigma(jlev))
!
!      avoid negative qsat
!
       zqsat(:)=AMIN1(zqsat(:),rdbrv)
!
       zcor(:)=1./(1.-(1./rdbrv-1.)*zqsat(:))
       zqsat(:)=zqsat(:)*zcor(:)

!      Fix for problem with higher Mars atmosphere

       where (zqsat(:) < 0.0)
          zqsat(:) = 0.0
       endwhere

!      Add noise to precipitation

       zqsto(:) = zqsat(:) ! modifiable zqsat
       if (nstorain > 0) then 
         do jhor = 1, NHOR 
           call get_random_root(zrand,100) ! get 100 random numbers
           if (zq(jhor)<=zqsat(jhor).and.zq(jhor)>0.9*zqsat(jhor)) then
             zqdiffm = 0.0
             do j = 1 , 100
               zqdiff = (zrand(j)-0.5) * 0.2 * zqsat(jhor)
               if (zqdiff > zqsat(jhor)-zq(jhor)) then 
                 zqdiffm = zqdiffm + zqdiff
               endif
             enddo ! j
             zqsto(jhor) = zqsat(jhor) - zqdiffm * 0.01 ! / 100.0
           endif ! zqsat <= zq < 0.9 zqsat
         enddo ! jhor
       endif ! (nstorain > 0)

!     diagnostics: check # of cells with supersaturation

!     ic = 0
!     do jhor = 1 , NHOR
!        if (zq(jhor) > zqsat(jhor)) ic=ic+1
!     enddo
!     write (77,'(i5,2f12.4)') ic,sum(zq),sum(zqsat)

!
!     look for supersaturation
!
      where(zq(:) > zqsto(:))
!
!     make condensation (2 iterations)
!

        zdqdt(:)=(zqsto(:)-zq(:))                                       &
     &          /(1.0+zlcpe(:)*ra2s(zt(:))*(TMELT-ra4s(zt(:)))                          &
     &           *zqsat(:)*zcor(:)/ra4d(zt(:),ra4s(zt(:)))**2)
        ztn(:)=zt(:)-zdqdt(:)*zlcpe(:)
        zqn(:)=zq(:)+zdqdt(:)
        zqsat(:)=rdbrv*ra1s(ztn(:))*exp(min(80.,max(-80.,ra2s(ztn(:))*(ztn(:)-TMELT)/ra4d(ztn(:),ra4s(ztn(:))))))         &
     &          /(dp(:)*sigma(jlev))
!
!      avoid negative qsat
!
        zqsat(:)=AMIN1(zqsat(:),rdbrv)
!
        zcor(:)=1./(1.-(1./rdbrv-1.)*zqsat(:))
        zqsat(:)=zqsat(:)*zcor(:)
        zdqdt(:)=(zqsat(:)-zqn(:))                                      &
     &          /(1.0+zlcpe(:)*ra2s(ztn(:))*(TMELT-ra4s(ztn(:)))                          &
     &           *zqsat(:)*zcor(:)/ra4d(ztn(:),ra4s(ztn(:)))**2)
        ztn(:)=ztn(:)-zdqdt(:)*zlcpe(:)
        zqn(:)=zqn(:)+zdqdt(:)

!
!     final tendencies
!

        zdqdt(:)=(zqn(:)-zq(:))/deltsec2
        zdtdt(:)=(ztn(:)-zt(:))/deltsec2

!
!     add tendencies
!

        dqdt(:,jlev)=dqdt(:,jlev)+zdqdt(:)
        dtdt(:,jlev)=dtdt(:,jlev)+zdtdt(:)

!
!     add precipitation
!

        dprll(:,jlev)=-AMIN1(zdqdt(:),0.0)*dsigma(jlev)

       endwhere ! (zq(:) > zqsto(:))

!
!     dbug print out
!

       if(nprint==2) then
        allocate(zprf1(NLON*NLAT))
        allocate(zprf2(NLON*NLAT))
        allocate(zprf3(NLON*NLAT))
        allocate(zprf4(NLON*NLAT))
        allocate(zprf5(NLON*NLAT))
        allocate(zprf6(NLON*NLAT))
        allocate(zprf7(NLON*NLAT))
        call mpgagp(zprf1,zq,1)
        call mpgagp(zprf2,zt,1)
        call mpgagp(zprf3,zqsat,1)
        call mpgagp(zprf4,zdqdt,1)
        call mpgagp(zprf5,zdtdt,1)
        call mpgagp(zprf6,dprll(1,jlev),1)
        call mpgagp(zprf7,dp,1)
        if(mypid==NROOT) then
         if(jlev==1) write(nud,*)'In mklsp:'
         write(nud,*)'L= ',jlev,' zt= ',zprf2(nprhor)                        &
     &         ,' zq= ',zprf1(nprhor),' zqsat= ',zprf3(nprhor)
         write(nud,*)'L= ',jlev,' dtdt= ',zprf5(nprhor)                      &
     &         ,' dqdt= ',zprf4(nprhor)
         write(nud,*)'L= ',jlev,' prl (mm/day)= ',zprf6(nprhor)*zprf7(nprhor)&
     &                                      *0.5*deltsec2*mtspd/ga
        endif
        deallocate(zprf1)
        deallocate(zprf2)
        deallocate(zprf3)
        deallocate(zprf4)
        deallocate(zprf5)
        deallocate(zprf6)
        deallocate(zprf7)
       endif

!
!     franks dbug
!

       if(ndiaggp==1) then
        dgp3d(:,jlev,7)=zdtdt(:)
        dgp3d(:,jlev,15)=zdqdt(:)*dp(:)*dsigma(jlev)/ga/1000.
       endif
!
!     energy diagnostics
!
       if(nenergy > 0) then
        denergy(:,11)=denergy(:,11)                                     &
     &               +zdtdt(:)                                          &
     &               *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
        if(nener3d > 0) then 
         dener3d(:,jlev,11)=zdtdt(:)                                    &
     &                   *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
        endif
        do jhor=1,NHOR
!        Phase choice for the latent heat released by condensation. Below the
!        melting point the vapour goes to ice and sublimation applies; above it
!        the vapour goes to liquid and vaporisation applies.
!
!        This was inverted, assigning als above TMELT and alv below. It sits
!        inside if(nenergy > 0) and feeds only denergy(:,15) and
!        dener3d(:,:,15), so the prognostic physics was never affected and no
!        completed run is wrong. But term 15 was, by als - alv at every
!        condensing gridpoint, which is exactly the quantity anyone enabling
!        these diagnostics is trying to measure.
!
!        The correct convention is used by the prognostic code in this same file
!        (rainmod.f90:731, 850, 944, 1047, all `if(ztnew < TMELT) zlcp=ALS`) and
!        by the surface latent heat flux in fluxmod.f90:687.
         if(zt(jhor) < TMELT) then
          zzal=als
         else
          zzal=alv
         endif
         denergy(jhor,15)=denergy(jhor,15)+zzal*zdqdt(jhor)             &
     &                                    *dsigma(jlev)*dp(jhor)/ga
         if(nener3d > 0) then
          dener3d(jhor,jlev,15)=zzal*zdqdt(jhor)                        &
     &                         *dsigma(jlev)*dp(jhor)/ga
         endif
        enddo
       endif
      enddo

      return
      end subroutine mklsp

!     ==============
!     SUBROUTINE KUO
!     ==============

      subroutine kuo
      use rainmod

!
!     local arrays
!

      integer ilift(NHOR)    ! lifting level (= cloud base + 1)
      integer itop(NHOR)     ! cloud top level
      integer ishallow(NHOR) ! flag for shallow convection
      integer ideep(NHOR)    ! flag for deep convection
      real zqe(NHOR,NLEV)    ! moisture of environmental air
      real zte(NHOR,NLEV)    ! temperatur of environmental air
      real zdqtot(NHOR,NLEV) ! total moisture accession in resp. layer
      real zdqdt(NHOR,NLEV)  ! moisture diff. (parcel-environment)
      real zdtdt(NHOR,NLEV)  ! temperature diff. (parcel-environment)
      real zalcpe(NHOR,NLEV) ! help array for factors
      real zale(NHOR,NLEV)   ! help array for factors
      real zacpe(NHOR,NLEV)  ! help array for factors
      real zqp(NHOR)         ! humidity of lifted parcel
      real ztp(NHOR)         ! temperature of lifted parcel
      real zi(NHOR)          ! moisture supply in the collumn
      real zpt(NHOR)         ! energy surplus of the cloud (t-part)
      real zpq(NHOR)         ! energy surplus of the cloud (q-part)
      real zbeta(NHOR)       ! beta factor (new kuo scheme)
      real zpbeta(NHOR)      ! p-scaling for beta factor
      real zat(NHOR)         ! distribution factor (temperature)
      real zaq(NHOR)         ! distribution factor (moisture)
      real zptop(NHOR)       ! cloud top pressure
      real zdqdts(NHOR,NLEV) ! dq/dt due to shallow convection
      real zdtdts(NHOR,NLEV) ! dt/dt due to shallow convection
      real zrhm(NHOR)        ! mean relative humidity (for beta)

      real zdqdtold(NHOR,NLEV)    ! old q-tendency (for energy diagn.)

!
!     array for momentum mixing
!
      real zue(NHOR,NLEV)    ! u of environmental air
      real zve(NHOR,NLEV)    ! v of environmental air
      real zdudt(NHOR,NLEV)  ! u-momentum difference (cloud-environment)
      real zdvdt(NHOR,NLEV)  ! v-momentum difference (cloud-environment)
      real zau(NHOR)         ! distribution factor (momentum)
      real zup(NHOR)         ! reference (cloud) u
      real zvp(NHOR)         ! reference (cloud) v
      real zsums(NHOR)       ! sum(dsigma) for mixed levels

!
!     allocatable arrays for dbug diagnostic
!

      real, allocatable :: zprf1(:,:)
      real, allocatable :: zprf2(:,:)
      real, allocatable :: zprf3(:,:)
      real, allocatable :: zprf4(:,:)
      real, allocatable :: zprf5(:)
      real, allocatable :: zprf6(:)
      real, allocatable :: zprf7(:,:)
      real, allocatable :: zprf8(:)
      real, allocatable :: zprf9(:)
      real, allocatable :: zprf10(:)
      real, allocatable :: zprf11(:)
      real, allocatable :: zprf12(:)
      real, allocatable :: zprf13(:)
      real, allocatable :: zprf14(:)

!
!*    0) initialize some fields
!

      ishallow(:)=0
      ilift(:)=-1
      itop(:)=-1
      icctot(:)=0
      zi(:)=0.
      zpt(:)=0.
      zpq(:)=0.
      zat(:)=0.
      zaq(:)=0.
      zbeta(:)=0.
      zpbeta(:)=0.
      zdtdt(:,:)=0.
      zdqdt(:,:)=0.
      icclev(:,:)=0
      dprcl(:,:)=0.
      dprscl(:,:)=0.
      zdtdts(:,:)=0.
      zdqdts(:,:)=0.
      zptop(:)=dp(:)

      if(nenergy > 0) then
       zdqdtold(:,:)=dqdt(:,1:NLEV)
      endif

!
!     moisture accession (level and column)
!

      zdqtot(:,:)=(dqt(:,1:NLEV)+dqdt(:,1:NLEV))*deltsec2

!
!     for original kuo (whole column) use the next loop
!
!     do jlev=1,NLEV
!      zi(:)=zi(:)+zdqtot(:,jlev)*dsigma(jlev)
!     enddo

!
!     franks dbug
!

      if(ndiaggp==1) then
       do jlev=1,NLEV
        dgp3d(:,jlev,16)=-dqdt(:,jlev)*dp(:)*dsigma(jlev)/ga/1000.
        dgp3d(:,jlev,18)=dqt(:,jlev)*dp(:)*dsigma(jlev)/ga/1000.
       enddo
      end if

!
!*    1) update q and t
!

      zqe(:,:)=dq(:,1:NLEV)+dqdt(:,1:NLEV)*deltsec2
      zte(:,:)=dt(:,1:NLEV)+dtdt(:,1:NLEV)*deltsec2

!
!     set L/CP (only rain here, phase transition in mkrain)
!

      zalcpe(:,:)=ALV/(acpd*(1.+ADV*dq(:,1:NLEV)))
      zacpe(:,:)=acpd*(1.+ADV*dq(:,1:NLEV))
      zale(:,:)=ALV

!
!*    2) search for lifting level
!
      if(ncsurf == 1) then

!     a) start at surface (lifting level only if dry unstable)
!

      zfac=sigma(NLEV)**akap
      do jhor=1,NHOR
       ztnew=dt(jhor,NLEP)*zfac
       if(zdqtot(jhor,NLEV) > 0. .and. ztnew > zte(jhor,NLEV)) then

!
!     surface air specific humidity
!

        zqsnl=rdbrv*ra1s(zte(jhor,NLEV))*exp(min(80.,max(-80.,ra2s(zte(jhor,NLEV))*(zte(jhor,NLEV)-TMELT)                  &
     &                          /ra4d(zte(jhor,NLEV),ra4s(zte(jhor,NLEV))))))                  &
     &       /(dp(jhor)*sigma(NLEV))
!
!      avoid negative qsat
!
        zqsnl=AMIN1(zqsnl,rdbrv)
!
        zqsnl=zqsnl/(1.-(1./rdbrv-1.)*zqsnl)
        zqnew=dq(jhor,NLEP)*AMIN1(1.,zqe(jhor,NLEV)/zqsnl)

!
!     saturation humidity:
!

        zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))              &
     &       /(dp(jhor)*sigma(NLEV))
!
!      avoid negative qsat
!
        zqsnl=AMIN1(zqsnl,rdbrv)
!
        zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
        zqsnl=zqsnl*zcor

!
!     condensation if supersaturated
!

        if(zqsnl < zqnew) then

!
!     update constants (ice/water phase)
!

         if(ztnew < TMELT) then
          zlcp=ALS/(acpd*(1.+ADV*zqnew))
         else
          zlcp=ALV/(acpd*(1.+ADV*zqnew))
         endif

!
!     temperature correction term
!

         zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))


!
!     update t and q
!

         zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
         ztnew=ztnew+zlcp*zrain
         zqnew=zqnew-zrain

!
!     second iteration:
!

         zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))             &
     &        /(dp(jhor)*sigma(NLEV))
!
!      avoid negative qsat
!
         zqsnl=AMIN1(zqsnl,rdbrv)
!
         zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
         zqsnl=zqsnl*zcor
         zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))
         zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
         ztnew=ztnew+zlcp*zrain
         zqnew=zqnew-zrain

!
!     if convection: set lifting level and parcel q,t (zpq,ztp)
!                    calculate prelim. dq,dt (zdqdt,zdtdt)
!                    update surplus of total energy (zp)
!

         ilift(jhor)=NLEP
         itop(jhor)=NLEV
         ztp(jhor)=ztnew
         zqp(jhor)=zqnew
         zqsa=rdbrv*ra1s(zte(jhor,NLEV))*exp(min(80.,max(-80.,ra2s(zte(jhor,NLEV))*(zte(jhor,NLEV)-TMELT)                  &
     &                          /ra4d(zte(jhor,NLEV),ra4s(zte(jhor,NLEV))))))                  &
     &       /(dp(jhor)*sigma(NLEV))
!
!      avoid negative qsat
!
         zqsa=AMIN1(zqsa,rdbrv)
!
         zqsa=zqsa/(1.-(1./rdbrv-1.)*zqsa)
         zdqdt(jhor,NLEV)=AMAX1(zqsa-zqe(jhor,NLEV),0.)
         zdtdt(jhor,NLEV)=ztp(jhor)-zte(jhor,NLEV)
         zpt(jhor)=zdtdt(jhor,NLEV)*dsigma(NLEV)*zacpe(jhor,NLEV)
         zpq(jhor)=zdqdt(jhor,NLEV)*dsigma(NLEV)*zale(jhor,NLEV)
         if(kbeta > 0 ) then
          zbeta(jhor)=AMIN1(1.,zqe(jhor,NLEV)/zqsa)*dsigma(NLEV)
          zpbeta(jhor)=dsigma(NLEV)
         endif

!
!     moisture accession (delete for original kuo)
!

         zi(jhor)=zdqtot(jhor,NLEV)*dsigma(NLEV)*zale(jhor,NLEV)
        endif
       endif
      enddo

      endif
!
!     b) continue search for free atmosphere
!
      do jlev=NLEM,1,-1
       jlep=jlev+1
       zfac=(sigma(jlev)/sigma(jlep))**akap
       do jhor=1,NHOR
        if(ilift(jhor) == -1                                            &
!    &    .and. zi(jhor) > 0.                   ! use for original kuo
     &    .and. zdqtot(jhor,jlep) > 0.) then

!
!     adiabatic uplift of parcel from below
!

         ztnew=zte(jhor,jlep)*zfac
         zqnew=zqe(jhor,jlep)

!
!     saturation humidity:
!

         zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))             &
     &        /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
         zqsnl=AMIN1(zqsnl,rdbrv)
! 
         zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
         zqsnl=zqsnl*zcor

!
!     condensation if supersaturated
!

         if(zqsnl < zqnew) then

!
!     update constants (ice/water phase)
!

          if(ztnew < TMELT) then
           zlcp=ALS/(acpd*(1.+ADV*zqnew))
          else
           zlcp=ALV/(acpd*(1.+ADV*zqnew))
          endif

!
!     temperature correction term
!

          zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))


!
!     update t and q
!

          zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
          ztnew=ztnew+zlcp*zrain
          zqnew=zqnew-zrain

!
!     second iteration:
!

          zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))            &
     &         /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
          zqsnl=AMIN1(zqsnl,rdbrv)
!
          zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
          zqsnl=zqsnl*zcor
          zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))
          zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
          ztnew=ztnew+zlcp*zrain
          zqnew=zqnew-zrain

!
!     check for buyoncy
!

          if(ztnew > zte(jhor,jlev)) then

!
!     if convection: set lifting level and parcel q,t (zpq,ztp)
!                    calculate prelim. dq,dt (zdqdt,zdtdt)
!                    update surplus of total energy (zp)
!

           ilift(jhor)=jlep
           itop(jhor)=jlev
           ztp(jhor)=ztnew
           zqp(jhor)=zqnew
           zqsa=rdbrv*ra1s(zte(jhor,jlev))*exp(min(80.,max(-80.,ra2s(zte(jhor,jlev))*(zte(jhor,jlev)-TMELT)                &
     &                           /ra4d(zte(jhor,jlev),ra4s(zte(jhor,jlev))))))                 &
     &         /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
           zqsa=AMIN1(zqsa,rdbrv)
!
           zqsa=zqsa/(1.-(1./rdbrv-1.)*zqsa)
           zdqdt(jhor,jlev)=AMAX1(zqsa-zqe(jhor,jlev),0.)
           zdtdt(jhor,jlev)=ztp(jhor)-zte(jhor,jlev)
           zpt(jhor)=zdtdt(jhor,jlev)*dsigma(jlev)*zacpe(jhor,jlev)
           zpq(jhor)=zdqdt(jhor,jlev)*dsigma(jlev)*zale(jhor,jlev)
           if(kbeta > 0 ) then
            zbeta(jhor)=AMIN1(1.,zqe(jhor,jlev)/zqsa)*dsigma(jlev)
            zpbeta(jhor)=dsigma(jlev)
           endif

!
!          check if lifting level is supersaturated
!

           ztnew=zte(jhor,jlep)
           zqnew=zqe(jhor,jlep)
           zqsnl=rdbrv*ra1s(zte(jhor,jlep))*exp(min(80.,max(-80.,ra2s(zte(jhor,jlep))*(zte(jhor,jlep)-TMELT)               &
     &                            /ra4d(zte(jhor,jlep),ra4s(zte(jhor,jlep))))))                &
     &         /(dp(jhor)*sigma(jlep))
!
!      avoid negative qsat
!
           zqsnl=AMIN1(zqsnl,rdbrv)
!
           zqsnl=zqsnl/(1.-(1./rdbrv-1.)*zqsnl)
           if(zqe(jhor,jlep) > zqsnl) then

!
!     update constants (ice/water phase)
!

           if(ztnew < TMELT) then
            zlcp=ALS/(acpd*(1.+ADV*zqnew))
           else
            zlcp=ALV/(acpd*(1.+ADV*zqnew))
           endif

!
!     temperature correction term
!

           zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))

!
!     update t and q
!

           zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
           ztnew=ztnew+zlcp*zrain
           zqnew=zqnew-zrain

!
!     second iteration:
!

           zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))            &
     &          /(dp(jhor)*sigma(jlep))
!
!      avoid negative qsat
!
           zqsnl=AMIN1(zqsnl,rdbrv)
!
           zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
           zqsnl=zqsnl*zcor
           zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))
           zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
           ztnew=ztnew+zlcp*zrain
           zqnew=zqnew-zrain
           zdqdt(jhor,jlep)=AMAX1(zqnew-zqe(jhor,jlep),0.)
           zdtdt(jhor,jlep)=ztnew-zte(jhor,jlep)
           zpt(jhor)=zdtdt(jhor,jlep)*dsigma(jlep)*zacpe(jhor,jlep)    &
     &              +zpt(jhor)
           zpq(jhor)=zdqdt(jhor,jlep)*dsigma(jlep)*zale(jhor,jlep)        &
     &              +zpq(jhor)
           if(kbeta > 0 ) then
            zbeta(jhor)=AMIN1(1.,zqe(jhor,jlep)/zqsnl)*dsigma(jlep)    &
     &                  +zbeta(jhor)
            zpbeta(jhor)=dsigma(jlep)+zpbeta(jhor)
           endif
           endif

!
!     moisture accession (delete for original kuo)
!

           zi(jhor)=zdqtot(jhor,jlev)*dsigma(jlev)*zale(jhor,jlev)      &
     &             +zdqtot(jhor,jlep)*dsigma(jlep)*zale(jhor,jlep)
          endif
         endif
        endif
       enddo
      enddo

!
!*    3) search for top level
!

      do jlev=NLEM,1,-1
       jlep=jlev+1
       zfac=(sigma(jlev)/sigma(jlep))**akap
       do jhor=1,NHOR
        if(jlep == itop(jhor)) then

!
!     3a) parcel uplift
!

         ztnew=ztp(jhor)*zfac
         zqnew=zqp(jhor)

!
!     saturation humidity
!

         zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))             &
     &        /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
         zqsnl=AMIN1(zqsnl,rdbrv)
!
         zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
         zqsnl=zqsnl*zcor

!
!     3b) more condensation
!

         if(zqsnl < zqnew) then

!
!     update constants (ice/water phase)
!

          if(ztnew < TMELT) then
           zlcp=ALS/(acpd*(1.+ADV*zqnew))
          else
           zlcp=ALV/(acpd*(1.+ADV*zqnew))
          endif

!
!     temperature correction term
!

          zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))

!
!     update t,q
!

          zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
          ztnew=ztnew+zlcp*zrain
          zqnew=zqnew-zrain

!
!     second iteration:
!

          zqsnl=rdbrv*ra1s(ztnew)*exp(min(80.,max(-80.,ra2s(ztnew)*(ztnew-TMELT)/ra4d(ztnew,ra4s(ztnew)))))            &
     &         /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
          zqsnl=AMIN1(zqsnl,rdbrv)
!
          zcor=1./(1.-(1./rdbrv-1.)*zqsnl)
          zqsnl=zqsnl*zcor
          zdqsdt=ra2s(ztnew)*(TMELT-ra4s(ztnew))*zqsnl*zcor/(ra4d(ztnew,ra4s(ztnew))*ra4d(ztnew,ra4s(ztnew)))
          zrain=(zqnew-zqsnl)/(1.+zlcp*zdqsdt)
          ztnew=ztnew+zlcp*zrain
          zqnew=zqnew-zrain

!
!     3c) check for buyoncy
!

          if(ztnew > zte(jhor,jlev)) then

!
!     3d) if further convection: update parcel q,t (zpq,ztp)
!                                calculate prelim. dq,dt (zdqdt,zdtdt)
!                                update surplus of total energy (zp)
!

           itop(jhor)=jlev
           ztp(jhor)=ztnew
           zqp(jhor)=zqnew
           zqsa=rdbrv*ra1s(zte(jhor,jlev))*exp(min(80.,max(-80.,ra2s(zte(jhor,jlev))*(zte(jhor,jlev)-TMELT)                &
     &                            /ra4d(zte(jhor,jlev),ra4s(zte(jhor,jlev))))))                &
     &         /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
           zqsa=AMIN1(zqsa,rdbrv)
!
           zqsa=zqsa/(1.-(1./rdbrv-1.)*zqsa)
           zdqdt(jhor,jlev)=AMAX1(zqsa-zqe(jhor,jlev),0.)
           zdtdt(jhor,jlev)=ztp(jhor)-zte(jhor,jlev)
           zpt(jhor)=zdtdt(jhor,jlev)*dsigma(jlev)*zacpe(jhor,jlev)    &
     &              +zpt(jhor)
           zpq(jhor)=zdqdt(jhor,jlev)*dsigma(jlev)*zale(jhor,jlev)     &
     &              +zpq(jhor)
           if(kbeta > 0 ) then
            zbeta(jhor)=AMIN1(1.,zqe(jhor,jlev)/zqsa)*dsigma(jlev)     &
     &                  +zbeta(jhor)
            zpbeta(jhor)=zpbeta(jhor)+dsigma(jlev)
           endif

!
!     moisture accession (delete for original kuo)
!

           zi(jhor)=zdqtot(jhor,jlev)*dsigma(jlev)*zale(jhor,jlev)  &
     &             +zi(jhor)
          endif
         endif
        endif
       enddo
      enddo

!
!*    4) calc. moisture distribution factors
!

      zi(:)=AMAX1(0.,zi(:))

      if(kbeta==0) then

!
!     kuo without beta
!

!     THE DIVISOR IS THE MASK ITSELF, NEGATED, AND SO IS EXACTLY ZERO ON THE
!     LANES THE MASK DISCARDS. A `where` selects which lanes the ASSIGNMENT
!     stores and leaves the compiler free to evaluate the right-hand side on
!     every lane, and the declared -ffpe-trap=zero turns a discarded lane into
!     SIGFPE. The floor is inert on every kept lane, which the mask holds
!     strictly above zero, and keeps the discarded lane's quotient finite.
!     world-d016, the same mechanism as world-bhs and world-5a0.
       where(zpt(:)+zpq(:) > 0.)
        zat(:)=zi(:)/max(zpt(:)+zpq(:),1.0e-30)
        zaq(:)=zat(:)
       end where
      else
!
!     kuo with beta
!
!     a) beta computed from rel. humidity       
!
       zrhm(:)=0.
!      FLOORED FOR THE REASON GIVEN AT zat ABOVE. world-d016.
       where(zpbeta(:) > 0.) zrhm(:)=zbeta(:)/max(zpbeta(:),1.0e-30)
       zbeta(:)=1.
       where(zrhm(:) >= rhbeta) 
        zbeta(:)=((1.-zrhm(:))/(1.-rhbeta))**nbeta
       endwhere
!
!     b) beta give explicitely (for sensitivity studies, etc.)

       if(kbeta==2) zbeta(:)=rbeta        

!      FLOORED FOR THE REASON GIVEN AT zat ABOVE. world-d016.
       where(zpt(:) > 0.) zat(:)=zi(:)*(1.-zbeta(:))/max(zpt(:),1.0e-30)
       where(zpq(:) > 0.) zaq(:)=zi(:)*zbeta(:)/max(zpq(:),1.0e-30)

      endif

!
!*    5) update dqdt and dtdt, compute precip.
!
!
!     select points for shallow convection: top pressure needed
!     shallow convection if: 
!     a) not enought moisture convergence but unstable (zi=0)
!     b) convection to shallow (ptop > pdeep)
!
      if(nshallow == 1) then
       where(itop(:) > 0) zptop(:)=dp(:)*sigma(itop(:))
       where(itop(:) > 0 .and. zptop(:) > pdeep) ishallow(:)=1
       where(itop(:) > 0 .and. zi(:) <= 0.) ishallow(:)=1
      endif

      do jlev=1,NLEV
!
!     select points with deep convection
!
       ideep(:)=0
       where(ilift(:) >= jlev .and. itop(:) <= jlev .and. zi(:) > 0.    &
     &      .and. ishallow(:) == 0.)
        ideep(:)=1
       endwhere
!
!     5a) in cloud: add tendencies due to convection and sub. advection
!         lifting level: sub. advection. (dtdt != 0 only if level supersat)
!
       where(ideep(:) > 0)
         dqdt(:,jlev)=zaq(:)*zdqdt(:,jlev)/deltsec2                     &
     &               -dqt(:,jlev)
         dtdt(:,jlev)=zat(:)*zdtdt(:,jlev)/deltsec2                     &
     &               +dtdt(:,jlev)
!
!     5b) calc. precipitation
!
         dprcl(:,jlev)=zat(:)*zdtdt(:,jlev)*dsigma(jlev)/zalcpe(:,jlev) &
     &                /deltsec2
       endwhere
!
!     5c) original kuo:
!         rest of column: subtrac all q-tendencies (i.e. reset dqdt)
!
!      where(zi(:) > 0 .and. (jlev >= ilift(:) .or. jlev < itop(:)))
!       dqdt(:,jlev)=-1.*dqt(:,jlev)
!      endwhere

!
!     5d) flag and counter for clouds:
!

       where(dprcl(:,jlev) > 0.)
        icclev(:,jlev)=1
        icctot(:)=icctot(:)+1
       endwhere
       if(sigma(jlev) < 0.4) then
        where(icclev(:,jlev)==1 .and. itop(:)==jlev)
         icclev(:,jlev)=2
        endwhere
       endif

      enddo
!
!*    make shallow convection
!
      if(nshallow == 1) then
       call mkshallow(zte,zqe,ishallow,ilift,itop,zdtdts,zdqdts)
       dtdt(:,1:NLEV)=dtdt(:,1:NLEV)+zdtdts(:,1:NLEV)
       dqdt(:,1:NLEV)=dqdt(:,1:NLEV)+zdqdts(:,1:NLEV)
      endif
!
!*    6) momentum mixing
!

      if(nmoment == 1) then

!
!     6a) update u and v
!

       zue(:,:)=du(:,1:NLEV)+dudt(:,1:NLEV)*deltsec2
       zve(:,:)=dv(:,1:NLEV)+dvdt(:,1:NLEV)*deltsec2

!
!     6a) make distribution factor
!

       zau(:)=0.
!      FLOORED FOR THE REASON GIVEN AT zat ABOVE. world-d016.
       where(zpt(:)+zpq(:) > 0.)
        zau(:)=AMIN1(1.,zi(:)/max(zpt(:)+zpq(:),1.0e-30))
       end where

!
!     6b) reference u and v
!

       zup(:)=0.
       zvp(:)=0.
       zsums(:)=0.
       do jlev=1,NLEV
        where(ilift(:) >= jlev .and. itop(:) <= jlev .and. zi(:) > 0.   &
     &       .and. ishallow(:) == 0)
         zup(:)=zup(:)+zue(:,jlev)*dsigma(jlev)
         zvp(:)=zvp(:)+zve(:,jlev)*dsigma(jlev)
         zsums(:)=zsums(:)+dsigma(jlev)
        endwhere
       enddo
!      FLOORED FOR THE REASON GIVEN AT zat ABOVE. world-d016.
       where(zsums(:) > 0.)
        zup(:)=zup(:)/max(zsums(:),1.0e-30)
        zvp(:)=zvp(:)/max(zsums(:),1.0e-30)
       endwhere

!
!     6c) make and add tendencies
!
!      THE MOMENTUM DIFFERENCES ARE PRESET ON EVERY LANE. zdudt and zdvdt are
!      automatic locals with no initialiser and were written only inside the
!      convecting mask below, where the next two statements read them back. A
!      `where` masks the ASSIGNMENT and not the evaluation, so on a lane that is
!      not convecting `dudt(:,jlev)+zdudt(:,jlev)/deltsec2` was formed from
!      whatever the stack held, and the declared -ffpe-trap turns an overflow or
!      a signalling word there into SIGFPE. world-d016's class.
!
!      THE PRESET IS INERT ON THE LANES THE MASK KEEPS. On a convecting lane
!      each is assigned two statements before it is read, in the same block and
!      on the same pass, and neither is read anywhere else in the routine. Zero
!      is the no-convection difference, which is what a discarded lane holds.
       zdudt(:,:)=0.
       zdvdt(:,:)=0.

       do jlev=1,NLEV
        where(ilift(:) >= jlev .and. itop(:) <= jlev .and. zi(:) > 0.   &
     &       .and. ishallow(:) == 0)
          zdudt(:,jlev)=zau(:)*(zup(:)-zue(:,jlev))
          zdvdt(:,jlev)=zau(:)*(zvp(:)-zve(:,jlev))
          dudt(:,jlev)=dudt(:,jlev)+zdudt(:,jlev)/deltsec2
          dvdt(:,jlev)=dvdt(:,jlev)+zdvdt(:,jlev)/deltsec2
        endwhere
       enddo

      endif
!
!*    dbug diagnostic for nprint==2 (see pumamod)
!

      if(nprint==2) then
       allocate(zprf1(NLON*NLAT,NLEV))
       allocate(zprf2(NLON*NLAT,NLEV))
       allocate(zprf3(NLON*NLAT,NLEV))
       allocate(zprf4(NLON*NLAT,NLEV))
       allocate(zprf5(NLON*NLAT))
       allocate(zprf6(NLON*NLAT))
       allocate(zprf7(NLON*NLAT,NLEV))
       allocate(zprf8(NLON*NLAT))
       allocate(zprf9(NLON*NLAT))
       allocate(zprf10(NLON*NLAT))
       allocate(zprf13(NLON*NLAT))
       allocate(zprf11(NHOR))
       allocate(zprf12(NHOR))
       allocate(zprf14(NHOR))
       zprf11(:)=real(ilift(:))
       zprf12(:)=real(itop(:))
       zprf14(:)=real(ishallow(:))
       call mpgagp(zprf1,zdqdt,NLEV)
       call mpgagp(zprf2,zdtdt,NLEV)
       call mpgagp(zprf3,zdqtot,NLEV)
       call mpgagp(zprf4,dqt,NLEV)
       call mpgagp(zprf5,zprf11,1)
       call mpgagp(zprf6,zprf12,1)
       call mpgagp(zprf13,zprf14,1)
       call mpgagp(zprf7,dprcl,NLEV)
       call mpgagp(zprf8,zaq,1)
       call mpgagp(zprf9,zat,1)
       call mpgagp(zprf10,zi,1)
       deallocate(zprf11)
       deallocate(zprf12)
       deallocate(zprf14)
       if(mypid==NROOT) then
        write(nud,*)'In Kuo:'
        write(nud,*)'ishallow= ',zprf13(nprhor)
        write(nud,*)'ilift= ',zprf5(nprhor),' itop= ',zprf6(nprhor)
        do jlev=1,NLEV
         write(nud,*)'L= ',jlev,' dqtot= ',zprf3(nprhor,jlev)                &
     &                    ,' dqt= ',zprf4(nprhor,jlev)
         if(zprf5(nprhor) >= jlev .and. zprf6(nprhor) <= jlev           &
     &     .and. zprf10(nprhor) > 0. .and. zprf13(nprhor) == 0) then
          zzdt=zprf9(nprhor)*zprf2(nprhor,jlev)/deltsec2
          zzdq=zprf8(nprhor)*zprf1(nprhor,jlev)/deltsec2
          write(nud,*)'L= ',jlev,' dtdt= ',zzdt,' dqdt= ',zzdq
          write(nud,*)'L= ',jlev,' prc (mm/day)= '                           &
     &                     ,zprf7(nprhor,jlev)*1000.*mtspd*deltsec2*0.5
         endif
        enddo
       endif
       deallocate(zprf1)
       deallocate(zprf2)
       deallocate(zprf3)
       deallocate(zprf4)
       deallocate(zprf5)
       deallocate(zprf6)
       deallocate(zprf7)
       deallocate(zprf8)
       deallocate(zprf9)
       deallocate(zprf10)
       deallocate(zprf13)
      endif
!
!     franks dbug
!
      if(ndiaggp==1) then
       do jlev=1,NLEV
        where(ilift(:) >= jlev .and. itop(:) <= jlev .and. zi(:) > 0.   &
     &       .and. ishallow(:) == 0)
         dgp3d(:,jlev,8)=zat(:)*zdtdt(:,jlev)/deltsec2
         dgp3d(:,jlev,16)=(zaq(:)*zdqdt(:,jlev)-zdqtot(:,jlev))/deltsec2&
     &                   *dp(:)*dsigma(jlev)/ga/1000.
        elsewhere
         dgp3d(:,jlev,8)=0.
         dgp3d(:,jlev,16)=0.
        endwhere
        if(nshallow > 0) then
         dgp3d(:,jlev,8)=dgp3d(:,jlev,8)+zdtdts(:,jlev)
         dgp3d(:,jlev,16)=dgp3d(:,jlev,16)+zdqdts(:,jlev)
        endif
       enddo
      end if
!
!     energy diagnostics
!
      if(nenergy > 0) then
       denergy(:,12)=0.
       denergy(:,16)=0.
       do jlev=1,NLEV
        where(ilift(:) >= jlev .and. itop(:) <= jlev .and. zi(:) > 0.   &
     &       .and.ishallow(:) == 0)
         denergy(:,12)=denergy(:,12)                                    &
     &                +zat(:)*zdtdt(:,jlev)/deltsec2                    &
     &                *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
        endwhere
        denergy(:,16)=denergy(:,16)                                     &
     &               +alv*(dqdt(:,jlev)-zdqdtold(:,jlev))               &
     &               *dsigma(jlev)*dp(:)/ga
        if(nshallow == 1) then
         denergy(:,12)=denergy(:,12)                                    &
     &                +zdtdts(:,jlev)/deltsec2                          &
     &                *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
         denergy(:,16)=denergy(:,16)                                    &
     &                +alv*zdqdts(:,jlev)                               &
     &                *dsigma(jlev)*dp(:)/ga
        endif
       enddo
       if(nener3d > 0) then
        dener3d(:,:,12)=0.
        dener3d(:,:,16)=0.
        do jlev=1,NLEV
         where(ilift(:) >= jlev .and. itop(:) <= jlev .and. zi(:) > 0.  &
     &        .and.ishallow(:) == 0)
          dener3d(:,jlev,12)=zat(:)*zdtdt(:,jlev)/deltsec2              &
     &                   *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
         endwhere
         dener3d(:,jlev,16)=alv*(dqdt(:,jlev)-zdqdtold(:,jlev))         &
     &                     *dsigma(jlev)*dp(:)/ga
         if(nshallow == 1) then
          dener3d(:,jlev,12)=dener3d(:,jlev,12)                         &
     &                      +zdtdts(:,jlev)/deltsec2                    &
     &                   *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
          dener3d(:,jlev,16)=dener3d(:,jlev,16)                         &
     &                      +alv*zdqdts(:,jlev)                         &
     &                      *dsigma(jlev)*dp(:)/ga
         endif
        enddo
       endif
      endif
!
      return
      end subroutine kuo

!     ====================
!     SUBROUTINE MKSHALLOW
!     ====================

      subroutine mkshallow(pt,pq,kshallow,klift,ktop,pdtdt,pdqdt)
      use rainmod
!
!     calculate t,q tendencies due to shallow convection
!     (i.e. vertical diffusion using the ECHAM semi-implicit scheme)
!
      integer kshallow(NHOR)
      integer klift(NHOR)
      integer ktop(NHOR)
      integer kktop(NHOR)
!
      real pt(NHOR,NLEV)
      real pq(NHOR,NLEV)
      real pdtdt(NHOR,NLEV)
      real pdqdt(NHOR,NLEV)
!
      real zdtdt(NHOR,NLEV)
      real zdudt(NHOR,NLEV)
      real zdvdt(NHOR,NLEV)
!
      real zkdiff(NHOR,NLEV)
      real ztn(NHOR,NLEV)
      real zqn(NHOR,NLEV)
      real zun(NHOR,NLEV)
      real zvn(NHOR,NLEV)
      real zt(NHOR,NLEV)
      real zq(NHOR,NLEV)
      real zu(NHOR,NLEV)
      real zv(NHOR,NLEV)
      real zebs(NHOR,NLEM)
      real zskap(NLEV),zskaph(NLEV)
      real zke(NHOR,NLEV),zken(NHOR,NLEV)
!
      real, allocatable :: zprf1(:,:)
      real, allocatable :: zprf2(:,:)
      real, allocatable :: zprf3(:,:)
      real, allocatable :: zprf4(:,:)
      real, allocatable :: zprf5(:)
      real, allocatable :: zprf6(:)
      real, allocatable :: zprf7(:)
      real, allocatable :: zprf8(:)
      real, allocatable :: zprf9(:)
      real, allocatable :: zprf10(:)
!
      zkonst1=ga*deltsec2/gascon
      zkonst2=rkshallow*zkonst1*ga/gascon
!
      zskap(:)=sigma(:)**akap
      zskaph(:)=sigmah(:)**akap
!
      zt(:,:)=pt(:,1:NLEV)
      zq(:,:)=pq(:,1:NLEV)
      pdqdt(:,:)=0.
      pdtdt(:,:)=0.
!
!     THE ELIMINATION'S LOCALS ARE PRESET ON EVERY LANE, NOT ONLY WHERE SHALLOW
!     CONVECTION IS DIAGNOSED. zebs, zqn, ztn, zke, zken and zdtdt are automatic
!     locals with no initialiser and every one of them was written only inside
!     `where(kshallow(:) > 0)`. A `where` masks the ASSIGNMENT and not the
!     evaluation, so on a lane with no shallow convection the tridiagonal
!     recursion below was reading the previous level's zebs, zqn and ztn out of
!     indeterminate stack memory: `zkdiff*(1.-zebs)` is a product with a stack
!     word, `zqn(:,jlev)+zebs(:,jlev)*zqn(:,jlep)` is a product of two, and the
!     declared -ffpe-trap=invalid,zero,overflow turns either into SIGFPE.
!     world-d016's class, the same shape as mktsoil.
!
!     THE PRESETS ARE INERT ON THE LANES THE MASK KEEPS. On a lane with
!     kshallow > 0 the top-layer elimination assigns zebs and zqn, and then ztn,
!     before the middle-layer elimination reads either, and the back-substitution
!     reads only what the elimination has already written; zke is assigned for
!     every level before zken reads it, and zdtdt is assigned one statement
!     before pdtdt reads it. Every consumer of any of them is itself inside
!     `where(kshallow(:) > 0)`, so no discarded lane reaches a stored field.
!
!     The values chosen are what the recursion produces on a lane it discards.
!     zkdiff is preset to 0 on every lane below and is written only where
!     kshallow > 0, so an unconverted lane has zebs = 0/(dsigma+0) = 0 and
!     zqn = dsigma*zq/dsigma = zq at every level, and ztn = zt likewise; the
!     kinetic-energy pair and the dissipation tendency are zero there.
      zebs(:,:)=0.
      zqn(:,:)=zq(:,:)
      ztn(:,:)=zt(:,:)
      zke(:,:)=0.
      zken(:,:)=0.
      zdtdt(:,:)=0.
!
!     modified ktop according to pdeepth
!
      kktop(:)=1
      do jlev=2,NLEM
       where(kshallow(:) > 0 .and. dp(:)*sigma(jlev) < pdeepth) 
        kktop(:)=jlev
       endwhere
      enddo
      ktop(:)=MAX(ktop(:),kktop(:))
!
!     0) modified diffusion coefficents
!
      zkdiff(:,:)=0.
      do jlev=1,NLEM
       jlp=jlev+1
       zrdsig=1./(sigma(jlp)-sigma(jlev))
       zfac=zkonst2*sigmah(jlev)*sigmah(jlev)*zrdsig
       do jhor=1,NHOR
!
!     within cloud + cloud base
!
        if(kshallow(jhor) > 0 .and. jlev >= ktop(jhor)                  &
     &    .and. jlev < klift(jhor)) then
         zrthl=(dsigma(jlp)+dsigma(jlev))                               &
     &        /(zt(jhor,jlev)*dsigma(jlp)+zt(jhor,jlp)*dsigma(jlev))
         zkdiff(jhor,jlev)=zfac*zrthl*zrthl
        endif
!
!     top entrainment
!
        if(kshallow(jhor) > 0 .and. jlev+1 == ktop(jhor)) then
         zrthl=(dsigma(jlp)+dsigma(jlev))                               &
     &        /(zt(jhor,jlev)*dsigma(jlp)+zt(jhor,jlp)*dsigma(jlev))
         zzqs=rdbrv*ra1s(zt(jhor,jlev))*exp(min(80.,max(-80.,ra2s(zt(jhor,jlev))*(zt(jhor,jlev)-TMELT)                   &
     &                     /ra4d(zt(jhor,jlev),ra4s(zt(jhor,jlev))))))                        &
     &       /(dp(jhor)*sigma(jlev))
!
!      avoid negative qsat
!
         zzqs=AMIN1(zzqs,rdbrv)
!
         zcor=1./(1.-(1./rdbrv-1.)*zzqs)
         zzqs=zzqs*zcor
         zzqsp=rdbrv*ra1s(zt(jhor,jlp))*exp(min(80.,max(-80.,ra2s(zt(jhor,jlp))*(zt(jhor,jlp)-TMELT)                   &
     &                     /ra4d(zt(jhor,jlp),ra4s(zt(jhor,jlp))))))                         &
     &       /(dp(jhor)*sigma(jlp))
!
!      avoid negative qsat
!
         zzqsp=AMIN1(zzqsp,rdbrv)
!
         zcor=1./(1.-(1./rdbrv-1.)*zzqsp)
         zzqsp=zzqsp*zcor
         zrh=zq(jhor,jlev)/zzqs
         zrhp=zq(jhor,jlp)/zzqsp
         zzf=ABS((zrh-0.8)/0.2*(zrhp-zrh))
         zkdiff(jhor,jlev)=zfac*zrthl*zrthl*zzf
        endif
       enddo
      enddo
!
!     1. semi implicit scheme
!
!     1a moisture diffusion
!
!     top layer elimination
!
      where(kshallow(:) > 0)
       zebs(:,1)=zkdiff(:,1)/(dsigma(1)+zkdiff(:,1))
       zqn(:,1)=dsigma(1)*zq(:,1)/(dsigma(1)+zkdiff(:,1))
      endwhere
!
!     middle layer elimination
!
      do jlev=2,NLEM
       jlem=jlev-1
       where(kshallow(:) > 0)
        zebs(:,jlev)=zkdiff(:,jlev)                                     &
     &              /(dsigma(jlev)+zkdiff(:,jlev)                       &
     &               +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
        zqn(:,jlev)=(zq(:,jlev)*dsigma(jlev)                            & 
     &              +zkdiff(:,jlem)*zqn(:,jlem))                        &
     &             /(dsigma(jlev)+zkdiff(:,jlev)                        &
     &              +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
       endwhere
      enddo
!
!     bottom layer elimination
!
      where(kshallow(:) > 0)
       zqn(:,NLEV)=(zq(:,NLEV)*dsigma(NLEV)+zkdiff(:,NLEM)*zqn(:,NLEM)) &
     &            /(dsigma(NLEV)+zkdiff(:,NLEM)*(1.-zebs(:,NLEM)))
      endwhere
!
!     back-substitution
!
      do jlev=NLEM,1,-1
       jlep=jlev+1
       where(kshallow(:) > 0)
        zqn(:,jlev)=zqn(:,jlev)+zebs(:,jlev)*zqn(:,jlep)
       endwhere
      enddo
!
!     tendencies
!
      do jlev=1,NLEV
       where(kshallow(:) > 0)      
        pdqdt(:,jlev)=(zqn(:,jlev)-zq(:,jlev))/deltsec2
       endwhere
      enddo
!
!     2b potential temperature
!
      do jlev=1,NLEM
       where(kshallow(:) > 0)
        zkdiff(:,jlev)=zkdiff(:,jlev)*zskaph(jlev)
       endwhere
      enddo
!
!     semi implicit scheme
!
!     top layer elimination
!
      where(kshallow(:) > 0)
       zebs(:,1)=zkdiff(:,1)/(dsigma(1)+zkdiff(:,1)/zskap(1))
       ztn(:,1)=dsigma(1)*zt(:,1)/(dsigma(1)+zkdiff(:,1)/zskap(1))
      endwhere
!
!     middle layer elimination
!
      do jlev=2,NLEM
       jlem=jlev-1
       where(kshallow(:) > 0)
        zebs(:,jlev)=zkdiff(:,jlev)                                     &
     &              /(dsigma(jlev)+(zkdiff(:,jlev)                      &
     &               +zkdiff(:,jlem)*(1.-zebs(:,jlem)/zskap(jlem)))     &
     &               /zskap(jlev))
        ztn(:,jlev)=(zt(:,jlev)*dsigma(jlev)                            &
     &              +zkdiff(:,jlem)/zskap(jlem)*ztn(:,jlem))            &
     &             /(dsigma(jlev)+(zkdiff(:,jlev)                       &
     &              +zkdiff(:,jlem)*(1.-zebs(:,jlem)/zskap(jlem)))      &
     &              /zskap(jlev))
       endwhere
      enddo
!
!     bottom layer elimination
!
      where(kshallow(:) > 0) 
       ztn(:,NLEV)=(zt(:,NLEV)*dsigma(NLEV)                             &
     &             +zkdiff(:,NLEM)*ztn(:,NLEM)/zskap(NLEM))             &
     &            /(dsigma(NLEV)+zkdiff(:,NLEM)/zskap(NLEV)             &
     &                          *(1.-zebs(:,NLEM)/zskap(NLEM)))
      endwhere
!
!     back-substitution
!
      do jlev=NLEM,1,-1
       jlep=jlev+1
       where(kshallow(:) > 0)
        ztn(:,jlev)=ztn(:,jlev)+zebs(:,jlev)*ztn(:,jlep)/zskap(jlep)
       endwhere
      enddo
!
!     tendencies
!
      do jlev=1,NLEV
       where(kshallow(:) > 0)
        pdtdt(:,jlev)=(ztn(:,jlev)-zt(:,jlev))/deltsec2
       endwhere
      enddo

      if(nmoment == 1) then
!
!     3 momentum
!
       zu(:,:)=du(:,1:NLEV)
       zv(:,:)=dv(:,1:NLEV)
!
!      PRESET ON EVERY LANE, for the reason argued at the top of the routine:
!      zun, zvn, zdudt and zdvdt are automatic locals written only under
!      `where(kshallow(:) > 0)` and read inside the same blocks. They are preset
!      here rather than there because zu and zv, the values a discarded lane
!      keeps, are not formed until this branch is entered. Inert on the lanes
!      the mask keeps: the elimination writes zun and zvn at every level before
!      the back-substitution reads them, and zdudt and zdvdt are read one
!      statement after they are written.
       zun(:,:)=zu(:,:)
       zvn(:,:)=zv(:,:)
       zdudt(:,:)=0.
       zdvdt(:,:)=0.
!
!     top layer elimination
!
       where(kshallow(:) > 0)
        zebs(:,1)=zkdiff(:,1)/(dsigma(1)+zkdiff(:,1))
        zun(:,1)=dsigma(1)*zu(:,1)/(dsigma(1)+zkdiff(:,1))
        zvn(:,1)=dsigma(1)*zv(:,1)/(dsigma(1)+zkdiff(:,1))
       endwhere
!
!     middle layer elimination
!
       do jlev=2,NLEM
        jlem=jlev-1
        where(kshallow > 0)
         zebs(:,jlev)=zkdiff(:,jlev)                                     &
     &               /(dsigma(jlev)+zkdiff(:,jlev)                       &
     &              +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
         zun(:,jlev)=(zu(:,jlev)*dsigma(jlev)+zkdiff(:,jlem)*zun(:,jlem))&
     &              /(dsigma(jlev)+zkdiff(:,jlev)                        &
     &             +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
         zvn(:,jlev)=(zv(:,jlev)*dsigma(jlev)+zkdiff(:,jlem)*zvn(:,jlem))&
     &              /(dsigma(jlev)+zkdiff(:,jlev)                        &
     &               +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
        endwhere
       enddo
!
!     bottom layer elimination
! 
       where(kshallow(:) > 0)
        zun(:,NLEV)=(zu(:,NLEV)*dsigma(NLEV)+zkdiff(:,NLEM)*zun(:,NLEM))&
     &             /(dsigma(NLEV)+zkdiff(:,NLEM)*(1.-zebs(:,NLEM)))
        zvn(:,NLEV)=(zv(:,NLEV)*dsigma(NLEV)+zkdiff(:,NLEM)*zvn(:,NLEM))&
     &             /(dsigma(NLEV)+zkdiff(:,NLEM)*(1.-zebs(:,NLEM)))
       endwhere
!
!     back-substitution
!
       do jlev=NLEM,1,-1
        jlep=jlev+1
        where(kshallow(:) > 0)
         zun(:,jlev)=zun(:,jlev)+zebs(:,jlev)*zun(:,jlep)
         zvn(:,jlev)=zvn(:,jlev)+zebs(:,jlev)*zvn(:,jlep)
        endwhere
       enddo
!
!     tendencies
!
       do jlev=1,NLEV
        where(kshallow(:) > 0)
         zdudt(:,jlev)=(zun(:,jlev)-zu(:,jlev))/deltsec2
         zdvdt(:,jlev)=(zvn(:,jlev)-zv(:,jlev))/deltsec2
         dudt(:,jlev)=dudt(:,jlev)+zdudt(:,jlev)
         dvdt(:,jlev)=dvdt(:,jlev)+zdvdt(:,jlev)
        endwhere
       enddo
!
!     temp.-tendencies due to the loss of kin.energy (energy-conservation)
!
       if(ndheat > 0) then
!
!     compute diffusion of ekin (needs to be substracted)
!
        do jlev=1,NLEV
         where(kshallow(:) > 0)
          zke(:,jlev)=0.5*(zu(:,jlev)*zu(:,jlev)+zv(:,jlev)*zv(:,jlev))
         endwhere
        enddo
        where(kshallow(:) > 0)
         zebs(:,1)=zkdiff(:,1)/(dsigma(1)+zkdiff(:,1))
         zken(:,1)=dsigma(1)*zke(:,1)/(dsigma(1)+zkdiff(:,1))
        endwhere
        do jlev=2,NLEM
         jlem=jlev-1
         where(kshallow(:) > 0)
          zebs(:,jlev)=zkdiff(:,jlev)                                   &
     &                /(dsigma(jlev)+zkdiff(:,jlev)                     &
     &                 +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
          zken(:,jlev)=(zke(:,jlev)*dsigma(jlev)                        &
     &                 +zkdiff(:,jlem)*zken(:,jlem))                    &
     &                /(dsigma(jlev)+zkdiff(:,jlev)                     &
     &                 +zkdiff(:,jlem)*(1.-zebs(:,jlem)))
         endwhere
        enddo
        where(kshallow(:) > 0)
         zken(:,NLEV)=(zke(:,NLEV)*dsigma(NLEV)                         &
     &                +zkdiff(:,NLEM)*zken(:,NLEM))                     &
     &               /(dsigma(NLEV)+zkdiff(:,NLEM)*(1.-zebs(:,NLEM)))
        endwhere
        do jlev=NLEM,1,-1
         jlep=jlev+1
         where(kshallow(:) > 0)
          zken(:,jlev)=zken(:,jlev)+zebs(:,jlev)*zken(:,jlep)
         endwhere
        enddo
!
!     temperature tendencies du to ekin dissipation
!
        do jlev=1,NLEV
         where(kshallow(:) > 0)
          zdtdt(:,jlev)=-((zun(:,jlev)*zun(:,jlev)                      &
     &                    -zu(:,jlev)*zu(:,jlev)                        &
     &                    +zvn(:,jlev)*zvn(:,jlev)                      &
     &                    -zv(:,jlev)*zv(:,jlev))/deltsec2              &
     &                    -(zken(:,jlev)-zke(:,jlev))/deltsec2)         &
     &                 *0.5/acpd/(1.+adv*dq(:,jlev))
          pdtdt(:,jlev)=pdtdt(:,jlev)+zdtdt(:,jlev)
          zdtdt(:,jlev)=0.
         endwhere
        enddo
       endif
      endif
!
!*    dbug diagnostic for nprint==2 (see pumamod)
!
      if(nprint==2) then
       allocate(zprf1(NLON*NLAT,NLEV))
       allocate(zprf2(NLON*NLAT,NLEV))
       allocate(zprf3(NLON*NLAT,NLEV))
       allocate(zprf4(NLON*NLAT,NLEV))
       allocate(zprf5(NLON*NLAT))
       allocate(zprf6(NLON*NLAT))
       allocate(zprf7(NLON*NLAT))
       allocate(zprf8(NHOR))
       allocate(zprf9(NHOR))
       allocate(zprf10(NHOR))
       zprf8(:)=real(klift(:))
       zprf9(:)=real(ktop(:))
       zprf10(:)=real(kshallow(:))
       call mpgagp(zprf1,pt,NLEV)
       call mpgagp(zprf2,pq,NLEV)
       call mpgagp(zprf3,pdtdt,NLEV)
       call mpgagp(zprf4,pdqdt,NLEV)
       call mpgagp(zprf5,zprf8,1)
       call mpgagp(zprf6,zprf9,1)
       call mpgagp(zprf7,zprf10,1)
       deallocate(zprf8)
       deallocate(zprf9)
       deallocate(zprf10)
       if(mypid==NROOT) then
        write(nud,*)'In mkshallow:'
        write(nud,*)'kshallow= ',zprf7(nprhor),' total= ',SUM(nint(zprf7))
        write(nud,*)'ilift= ',zprf5(nprhor),' itop= ',zprf6(nprhor)
        do jlev=1,NLEV
         zztn=zprf1(nprhor,jlev)+zprf3(nprhor,jlev)*deltsec2
         zzqn=zprf2(nprhor,jlev)+zprf4(nprhor,jlev)*deltsec2
         write(nud,*)'L= ',jlev,' t= ',zprf1(nprhor,jlev)                    &
     &                    ,' q= ',zprf2(nprhor,jlev)                    
         write(nud,*)'L= ',jlev,' tnew= ',zztn,' dtdt= ',zprf3(nprhor,jlev)  &
     &                    ,' qnew= ',zzqn,' dqdt= ',zprf4(nprhor,jlev)  
        enddo
       endif
       deallocate(zprf1)
       deallocate(zprf2)
       deallocate(zprf3)
       deallocate(zprf4)
       deallocate(zprf5)
       deallocate(zprf6)
       deallocate(zprf7)
      endif
!
      return
      end subroutine mkshallow

!     ===================
!     SUBROUTINE MKCLOUDS
!     ===================

      subroutine mkclouds
      use rainmod
!
!     compute cloud properties (cover and liquid water content)
!

      parameter(zclmax=1.)
!     THE CONVECTIVE CLOUD-COVER FIT, zcc = zcca + zccb*log(convective rain
!     rate). The rate it is fitted against is a CELL MEAN, so the same simulated
!     storm spread over a smaller cell gives a larger rate and more cover: the
!     cloud fraction of a convecting region is rung dependent through this pair
!     alone. Anchored to T21, with no NLAT term upstream. world-khn.
!
!     THIS PAIR DOES NOT TAKE rcritwidth's SCALING, and the reason is that they
!     are not the same kind of quantity. rcrit encodes the WIDTH of a subgrid
!     scalar distribution, which Kolmogorov-Obukhov-Corrsin gives an exponent
!     for; zcca and zccb encode how a convecting AREA dilutes into a cell, and
!     the exponent there is set by the unresolved convective area fraction. A
!     storm small against the cell dilutes as L^-2 and one that fills the cell
!     does not dilute at all, so the correction that would hold zcc fixed,
!     zcca -> zcca + 2*zccb*ln(NLATREF/NLAT), is exact only in the first limit
!     and wrong by up to that whole term in the second. The model carries no
!     convective area fraction, so nothing here can tell the two limits apart
!     and no exponent between them is derivable from what this scheme holds.
!
!     They therefore stay irreducible and anchored, which is a different verdict
!     from rcrit's and is reached for a different reason: not that a subgrid
!     scale cannot be sourced, but that the dependence has a free exponent this
!     scheme cannot determine. Writing one in would be a fit wearing a
!     derivation's clothes. What would settle it is a convective area fraction
!     carried alongside the rate, which is a scheme change and not a constant.
!     world-o12h.
      parameter(zcca=0.245,zccb=0.125)
      parameter(zccmax=0.8,zccmin=0.05)

      real zq(NHOR),zt(NHOR),zqsat(NHOR),zrh(NHOR)
      real zrcrit(NHOR),zccconv(NHOR),zcctot(NHOR)
      real zwfac(NHOR),zcc(NHOR)
      real zzf(NHOR,NLEV),zzh(NHOR),zdh(NHOR)

!
!*    preset
!

      dql(:,:)=0.
      dcc(:,1:NLEV)=0.
      zcctot(:)=zccmin
      zccconv(:)=zccmin

!
!*    convective cloud cover for random overlab:
!

      zrfac = solar_day * 1000.0 ! convert m/s into mm/day
!
!     BOTH FLOORS BELOW ARE THE MASK MADE STRUCTURAL. A `where` masks the
!     ASSIGNMENT and not the evaluation, so a lane with no convective rain still
!     forms log(0) and 1/icctot, and the production profile traps on both.
!
!     Neither can bind on a lane the mask keeps. The AMAX1(zccmin,...) on the
!     next line already flattens everything below 0.21 mm/day onto zccmin --
!     that is where zcca + zccb*log reaches zccmin -- and the floor sits at
!     1e-30, thirty decades inside the flattened region, so it cannot change a
!     value that survives. icctot counts the convecting layers and is at least 1
!     wherever there is convective rain to count; where it is not, the floor
!     replaces a division by zero rather than a number. world-5a0.
!
      where(dprc(:) > 0.)
       zcctot(:)=zcca+zccb*log(max(1.E-30,dprc(:)*zrfac))
       zcctot(:)=AMIN1(zccmax,AMAX1(zccmin,zcctot(:)))
       zccconv(:)=1.-(1.-zcctot(:))**(1./real(max(1,icctot(:))))
      end where

!
!*    cloud cover for the levels
!

      do jlev=1,NLEV
       zt(:)=dt(:,jlev)+dtdt(:,jlev)*deltsec2
       zq(:)=dq(:,jlev)+dqdt(:,jlev)*deltsec2
       zqsat(:)=rdbrv*ra1s(zt(:))*exp(min(80.,max(-80.,ra2s(zt(:))*(zt(:)-TMELT)/ra4d(zt(:),ra4s(zt(:))))))            &
     &         /(dp(:)*sigma(jlev))
!
!      avoid negative qsat
!
       zqsat(:)=AMIN1(zqsat(:),rdbrv)
!
       zqsat(:)=zqsat(:)/(1.-(1./rdbrv-1.)*zqsat(:))
       zrh(:)=zq(:)/zqsat(:)
!
!     convective clouds
!
!
!     a) cu/cb
!
       where(icclev(:,jlev) > 0)
        dcc(:,jlev)=zccconv(:)
       endwhere
!
!     b) ci
!
       where(icclev(:,jlev)==2 .and. zcctot(:) >= 0.3)
        dcc(:,jlev)=AMIN1(dcc(:,jlev)+2.*(zcctot(:)-0.3),zclmax)
       endwhere
!
!     reduce relative humidity
!
        zrh(:)=zrh(:)*(1.-dcc(:,jlev))
!
!     c) non convective clouds
!
       zrcrit(:)=rcrit(jlev)
       zwfac(:)=1.
       if(sigma(jlev) > 0.8 .and. clwfac > 0.)  then
        zwfac(:)=clwfac*AMAX1(0.,clwcrit1-dw(:,jlev))
        where(clwcrit2 > dw(:,jlev)) zwfac(:)=1.
       endif
       zcc(:)=zwfac(:)*AMAX1(0.,(zrh(:)-zrcrit(:))/(1.-zrcrit(:)))**2
       dcc(:,jlev)=AMIN1(dcc(:,jlev)+zcc(:),zclmax)

      enddo

!
!*    precipitable water (and z which is later used to compute dql)
!

      dqvi(:)=0.
      zzh(:)=0.
      do jlev=NLEV,2,-1
       dqvi(:)=dq(:,jlev)*dsigma(jlev)+dqvi(:)
       zdh(:)=-dt(:,jlev)*gascon/ga*ALOG(sigmah(jlev-1)/sigmah(jlev))
       zzf(:,jlev)=zzh(:)+zdh(:)*0.5
       zzh(:)=zzh(:)+zdh(:)
      enddo
      dqvi(:)=dq(:,1)*dsigma(1)+dqvi(:)
      zdh(:)=-dt(:,1)*gascon/ga*ALOG(sigma(1)/sigmah(1))*0.5
      zzf(:,1)=zzh(:)+zdh(:)

!
!     cloud liquid water (see CCM3 description: Kiehl et al. 1996 pp49+50)
!     and total cloud cover for random overlap
!

      dcc(:,NLEP)=1.
      dqvi(:)=dqvi(:)*dp(:)/ga
      zzh(:)=clwhsc*ALOG(1.+dqvi(:))
!
!     THE SCALE HEIGHT IS FLOORED IN THE DIVISOR, and the exponent is clamped
!     the way every other exponent in this file is. zzh is clwhsc*ALOG(1+dqvi)
!     and reaches exactly zero on a column with no water vapour at all, which
!     the mask excludes and the evaluation does not: -zzf/0 traps on
!     -ffpe-trap=zero. On a lane the mask keeps zzh is positive and the floor
!     cannot bind, and the clamp cannot change a value either, because the
!     MAX(dql,1.E-9) on the next line already flattens everything the clamp
!     could reach: exp(-80) times gascon*dt/(sigma*dp) is about 1e-34, which is
!     twenty-five decades below that floor. world-5a0.
!
      do jlev=1,NLEV
       where(zzh(:) > 0. .and. dcc(:,jlev) > 0.)
        dql(:,jlev)=clwref*EXP(min(80.,max(-80.,-zzf(:,jlev)/max(1.E-30,zzh(:)))))*gascon*dt(:,jlev)   &
     &             /(sigma(jlev)*dp(:))
        dql(:,jlev)=MAX(dql(:,jlev),1.E-9)
       endwhere
       dcc(:,NLEP)=dcc(:,NLEP)*(1.-dcc(:,jlev))
      enddo
      dcc(:,NLEP)=1.-dcc(:,NLEP)
!
      return
      end subroutine mkclouds

!     ==============
!     SUBROUTINE DCA
!     ==============

      subroutine mkdca
      use rainmod
!
!     calculate t and q tendencies due to dry convection
!
      integer itop(NHOR),ibase(NHOR),icon(NHOR)
      real zdtdt(NHOR,NLEV)
      real zdqdt(NHOR,NLEV)
      real zt(NHOR,NLEV),zth(NHOR,NLEV)
      real zq(NHOR,NLEV),zqn(NHOR,NLEV)
      real ztht(NHOR)
      real zqt(NHOR)
      real zsum1(NHOR),zsum2(NHOR)
      real zsumq1(NHOR),zsumq2(NHOR)
      real zskap(NLEV)
!
      do jlev = 1,NLEV
       zskap(jlev)=sigma(jlev)**akap
       zt(:,jlev)=dt(:,jlev)+dtdt(:,jlev)*deltsec2
       zth(:,jlev)=zt(:,jlev)/zskap(jlev)
       zq(:,jlev)=dq(:,jlev)+dqdt(:,jlev)*deltsec2
       zqn(:,jlev)=zq(:,jlev)
      enddo
!
      jiter=0
 1000 continue
       icon(:)=0
       ibase(:)=0
       itop(:)=NLEV
       ztht(:)=0.
       zqt(:)=0.
!      THE FOUR SUMS ARE PRESET SO THE MASKED DIVISION HAS A DIVISOR. zsum1,
!      zsum2, zsumq1 and zsumq2 are automatic locals with no initialiser and
!      were written only inside `where(zth(:,jlev) < zth(:,jlep))`, where they
!      are also divided by -- so on a lane that mask discards the divisor was
!      INDETERMINATE stack memory, and the declared -ffpe-trap turns whatever
!      the stack held into SIGFPE. world-d016.
!
!      The presets are inert. On a lane the mask keeps, both denominators are
!      ASSIGNED before they are read; the later accumulation is under
!      `itop(:) == jlev` for jlev below NLEM, which no lane still holding the
!      itop(:)=NLEV preset can satisfy. And the values chosen reproduce the
!      ztht(:)=0. and zqt(:)=0. presets two lines above on a discarded lane,
!      so the masked evaluation now computes exactly what those lanes already
!      hold.
       zsum1(:)=1.
       zsum2(:)=0.
       zsumq1(:)=1.
       zsumq2(:)=0.
       do jlev=1,NLEM
        jlep=jlev+1
        where(zth(:,jlev) < zth(:,jlep))
         ibase(:)=jlep
         itop(:)=jlev-1
         zsum1(:)=zskap(jlep)*dsigma(jlep)                              &
     &              +zskap(jlev)*dsigma(jlev)
         zsum2(:)=zskap(jlep)*dsigma(jlep)*zth(:,jlep)                  &
     &           +zskap(jlev)*dsigma(jlev)*zth(:,jlev)
         zsumq1(:)=dsigma(jlep)+dsigma(jlev)
         zsumq2(:)=dsigma(jlep)*zqn(:,jlep)+dsigma(jlev)*zqn(:,jlev)
         ztht(:)=zsum2(:)/zsum1(:)
         zqt(:)=zsumq2(:)/zsumq1(:)
         icon(:)=1
        endwhere
       enddo
       if(SUM(icon(:)) > 0) then
        do jlev=NLEM-1,1,-1
         where(itop(:) == jlev .and. zth(:,jlev) < ztht(:))
          itop(:)=jlev-1
          zsum1(:)=zsum1(:)+zskap(jlev)*dsigma(jlev)
          zsum2(:)=zsum2(:)+zskap(jlev)*dsigma(jlev)*zth(:,jlev)
          zsumq1(:)=zsumq1(:)+dsigma(jlev)
          zsumq2(:)=zsumq2(:)+dsigma(jlev)*zqn(:,jlev)
          ztht(:)=zsum2(:)/zsum1(:)
          zqt(:)=zsumq2(:)/zsumq1(:)
         endwhere
        enddo
        do jlev=1,NLEV
         where(jlev > itop(:) .and. jlev <= ibase(:))
          zth(:,jlev)=ztht(:)
          zqn(:,jlev)=zqt(:)
         endwhere
        enddo
        jiter=jiter+1
        if(jiter > 2*NLEV) goto 1001
        goto 1000
      endif
!
      do jlev=1,NLEV
       zdtdt(:,jlev)=(zth(:,jlev)*zskap(jlev)-zt(:,jlev))/deltsec2
       zdqdt(:,jlev)=(zqn(:,jlev)-zq(:,jlev))/deltsec2
       dtdt(:,jlev)=dtdt(:,jlev)+zdtdt(:,jlev)
       dqdt(:,jlev)=dqdt(:,jlev)+zdqdt(:,jlev)
      enddo
!
!     franks dbug
!
      if(ndiaggp==1) then
       dgp3d(:,1:NLEV,9)=zdtdt(:,1:NLEV)
       do jlev=1,NLEV
        dgp3d(:,jlev,17)=zdqdt(:,jlev)*dp(:)*dsigma(jlev)/ga/1000.
       enddo
      endif
!
!     energy diagnostics
!
      if(nenergy > 0) then
       denergy(:,13)=0.
       do jlev=1,NLEV
        denergy(:,13)=denergy(:,13)                                     &
     &               +zdtdt(:,jlev)                                     &
     &               *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
        if(nener3d > 0) then
         dener3d(:,jlev,13)=zdtdt(:,jlev)                               &
     &                   *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
        endif
       enddo
      endif
!
      return
 1001 continue
      end subroutine mkdca

      subroutine mkrain
      use rainmod
      parameter(zeps=0.)
!
      real zq(NHOR),zt(NHOR),zqsat(NHOR)
      real zlcpe(NHOR)       ! L/CP
      real zcor(NHOR)        ! correction term for saturation humidity
!
!*    convert rain <-> snow during its way down
!
      real :: zprc(NHOR)
      real :: zprl(NHOR)
      real :: zprsc(NHOR)
      real :: zprsl(NHOR)
      real :: zdqdt(NHOR)               ! q-change due to evap of rain
!     The per-cell re-evaporation fraction, recomputed at each of the four
!     sites below from that site's own precipitation flux. It is NOT masked by
!     the `where` that uses it -- see the note on masked lanes below -- so the
!     flux is floored at zero before the fractional power, which is what keeps
!     a lane the mask discards from forming a negative base.
      real :: zgam(NHOR)                ! re-evaporation fraction per cell
      real :: zdtdt(NHOR,NLEV)          ! t-change
      real :: zdqdts(NHOR,NLEV)         ! sublimation rate
      real :: zdqdtl(NHOR,NLEV)         ! evaporation rate
      real :: zlcp(NHOR)
!
!*    initialize
!
      zprc(:)=0.
      zprl(:)=0.
      zprsc(:)=0.
      zprsl(:)=0.
      zdtdt(:,:)=0.
      zdqdts(:,:)=0.
      zdqdtl(:,:)=0.
!
!     THE PHASE-CHANGE LOCALS ARE PRESET ON EVERY LANE. zlcp, zlcpe and zdqdt
!     are automatic locals with no initialiser and every one of them was written
!     only inside a `where`, and read inside the same block: zlcp by the
!     zdtdt it multiplies, zlcpe by the evaporation divisor
!     `1.0+zlcpe(:)*...`, and zdqdt by the three statements that follow it. A
!     `where` masks the ASSIGNMENT and not the evaluation, so a lane the mask
!     discarded was multiplying and dividing by whatever the stack held, and the
!     declared -ffpe-trap turns an overflow or a signalling word there into
!     SIGFPE. world-d016's class.
!
!     THE PRESETS ARE INERT ON THE LANES THE MASK KEEPS. Each of the three is
!     assigned at the head of the block that reads it, before the read, on the
!     same pass; and every consumer of any of them is inside that same block, so
!     no discarded lane reaches a stored field. Zero is the value each takes on
!     a lane with no phase change: no latent-heat difference, and no
!     evaporation. It also holds the premise the masked-division table already
!     records for the evaporation divisor -- one plus a product of NON-NEGATIVE
!     factors, zlcpe among them -- on the discarded lanes as well as the kept
!     ones.
      zlcp(:)=0.
      zlcpe(:)=0.
      zdqdt(:)=0.
!
!*    convert rain <-> snow according to temperature
!
      do jlev=1,NLEV
       zprc(:)=zprc(:)+dprcl(:,jlev)-dprscl(:,jlev)
       zprl(:)=zprl(:)+dprll(:,jlev)-dprsll(:,jlev)
       zprsc(:)=zprsc(:)+dprscl(:,jlev)
       zprsl(:)=zprsl(:)+dprsll(:,jlev)
       where(zprsc(:)+zprsl(:) > 0. .and. dt(:,jlev) > TMELT)
        zlcp(:)=(ALS-ALV)/(acpd*(1.+ADV*dq(:,jlev)))
        zdtdt(:,jlev)=-(zprsc(:)+zprsl(:))/dsigma(jlev)*zlcp(:)
        zprc(:)=zprsc(:)+zprc(:)
        zprl(:)=zprsl(:)+zprl(:)
        zprsc(:)=0.
        zprsl(:)=0.
       elsewhere(zprc(:)+zprl(:) > 0. .and. dt(:,jlev) <= TMELT)
        zlcp(:)=(ALS-ALV)/(acpd*(1.+ADV*dq(:,jlev)))
        zdtdt(:,jlev)=(zprc(:)+zprl(:))/dsigma(jlev)*zlcp(:)
        zprsc(:)=zprc(:)+zprsc(:)
        zprsl(:)=zprl(:)+zprsl(:)
        zprc(:)=0.
        zprl(:)=0.
       endwhere
!
!*     convert also according to surface temp.
!      (since melting of falling snow and, in particular,
!       freezing of rain is mayy not be incl. in surface scheme)
!
       if(jlev==NLEV) then
        where(zprsc(:)+zprsl(:) > 0. .and. dt(:,NLEP) > TMELT)
         zlcp(:)=(ALS-ALV)/(acpd*(1.+ADV*dq(:,jlev)))
         zdtdt(:,jlev)=-(zprsc(:)+zprsl(:))/dsigma(jlev)*zlcp(:)        &
     &                +zdtdt(:,jlev)
         zprc(:)=zprsc(:)+zprc(:)
         zprl(:)=zprsl(:)+zprl(:)
         zprsc(:)=0.
         zprsl(:)=0.
        elsewhere(zprc(:)+zprl(:) > 0. .and. dt(:,NLEP) <= TMELT)
         zlcp(:)=(ALS-ALV)/(acpd*(1.+ADV*dq(:,jlev)))
         zdtdt(:,jlev)=(zprc(:)+zprl(:))/dsigma(jlev)*zlcp(:)           &
     &                +zdtdt(:,jlev) 
         zprsc(:)=zprc(:)+zprsc(:)
         zprsl(:)=zprl(:)+zprsl(:)
         zprc(:)=0.
         zprl(:)=0.
        endwhere
       endif
!
!*     evaporation/sublimation of rain/snow
!
       if(nevapprec.eq.1) then
         zq(:)=dq(:,jlev)+dqdt(:,jlev)*deltsec2
         zt(:)=dt(:,jlev)+dtdt(:,jlev)*deltsec2
!
!        saturation humidity
! 
         zqsat(:)=rdbrv*ra1s(zt(:))*exp(min(80.,max(-80.,ra2s(zt(:))*(zt(:)-TMELT)/ra4d(zt(:),ra4s(zt(:))))))          &
     &         /(dp(:)*sigma(jlev))
!
!        avoid negative qsat
!
         zqsat(:)=AMIN1(zqsat(:),rdbrv)
!
         zcor(:)=1./(1.-(1./rdbrv-1.)*zqsat(:))
         zqsat(:)=zqsat(:)*zcor(:)
!        Fix for problem with higher Mars atmosphere
         where (zqsat(:) < 0.0)
           zqsat(:) = 0.0
         endwhere
!
         zgam(:)=gamma
         if(gamma <= 0.)                                                &
     &     zgam(:)=gamevap*deltsec2                                     &
     &            *(AMAX1(zprl(:),0.)*dp(:)/ga*1000./zvcoef)**GAMPEXP
         where((zq(:).lt.zqsat(:)).AND.zprl(:) > zeps)
           zlcpe(:)=ALV/(acpd*(1.+ADV*dq(:,jlev)))
           zdqdt(:)=AMIN1(zgam(:)*(zqsat(:)-zq(:))*dsigma(jlev)/deltsec2 &
     &                   /(1.0+zlcpe(:)*ra2s(zt(:))*(TMELT-ra4s(zt(:)))                 &
     &                   *zqsat(:)*zcor(:)/ra4d(zt(:),ra4s(zt(:)))**2)              &
     &                   ,zprl(:))
           zprl(:)=zprl(:)-zdqdt(:)
           zdqdt(:)=zdqdt(:)/dsigma(jlev)
           zdtdt(:,jlev)=zdtdt(:,jlev)-zdqdt(:)*zlcpe(:)
           zdqdtl(:,jlev)=zdqdtl(:,jlev)+zdqdt(:)
         endwhere
         zgam(:)=gamma
         if(gamma <= 0.)                                                &
     &     zgam(:)=gamevap*deltsec2                                     &
     &            *(AMAX1(zprc(:),0.)*dp(:)/ga*1000./zvcoef)**GAMPEXP
         where((zq(:).lt.zqsat(:)).AND.zprc(:) > zeps)
           zlcpe(:)=ALV/(acpd*(1.+ADV*dq(:,jlev)))
           zdqdt(:)=AMIN1(zgam(:)*(zqsat(:)-zq(:))*dsigma(jlev)/deltsec2 &
     &                   /(1.0+zlcpe(:)*ra2s(zt(:))*(TMELT-ra4s(zt(:)))                 &
     &                   *zqsat(:)*zcor(:)/ra4d(zt(:),ra4s(zt(:)))**2)              &
     &                   ,zprc(:))
           zprc(:)=zprc(:)-zdqdt(:)
           zdqdt(:)=zdqdt(:)/dsigma(jlev)
           zdtdt(:,jlev)=zdtdt(:,jlev)-zdqdt(:)*zlcpe(:)
           zdqdtl(:,jlev)=zdqdtl(:,jlev)+zdqdt(:)
         endwhere
         zgam(:)=gamma
         if(gamma <= 0.)                                                &
     &     zgam(:)=gamevap*deltsec2                                     &
     &            *(AMAX1(zprsl(:),0.)*dp(:)/ga*1000./zvcoef)**GAMPEXP
         where((zq(:).lt.zqsat(:)).AND.zprsl(:) > zeps)
           zlcpe(:)=ALS/(acpd*(1.+ADV*dq(:,jlev)))
           zdqdt(:)=AMIN1(zgam(:)*(zqsat(:)-zq(:))*dsigma(jlev)/deltsec2 &
     &                   /(1.0+zlcpe(:)*ra2s(zt(:))*(TMELT-ra4s(zt(:)))                 &
     &                   *zqsat(:)*zcor(:)/ra4d(zt(:),ra4s(zt(:)))**2)              &
     &                   ,zprsl(:))
           zprsl(:)=zprsl(:)-zdqdt(:)
           zdqdt(:)=zdqdt(:)/dsigma(jlev)
           zdtdt(:,jlev)=zdtdt(:,jlev)-zdqdt(:)*zlcpe(:)
           zdqdts(:,jlev)=zdqdts(:,jlev)+zdqdt(:)
         endwhere
         zgam(:)=gamma
         if(gamma <= 0.)                                                &
     &     zgam(:)=gamevap*deltsec2                                     &
     &            *(AMAX1(zprsc(:),0.)*dp(:)/ga*1000./zvcoef)**GAMPEXP
         where((zq(:).lt.zqsat(:)).AND.zprsc(:) > zeps)
           zlcpe(:)=ALS/(acpd*(1.+ADV*dq(:,jlev)))
           zdqdt(:)=AMIN1(zgam(:)*(zqsat(:)-zq(:))*dsigma(jlev)/deltsec2 &
     &                   /(1.0+zlcpe(:)*ra2s(zt(:))*(TMELT-ra4s(zt(:)))                 &
     &                   *zqsat(:)*zcor(:)/ra4d(zt(:),ra4s(zt(:)))**2)              &
     &                   ,zprsc(:))
           zprsc(:)=zprsc(:)-zdqdt(:)
           zdqdt(:)=zdqdt(:)/dsigma(jlev)
           zdtdt(:,jlev)=zdtdt(:,jlev)-zdqdt(:)*zlcpe(:)
           zdqdts(:,jlev)=zdqdts(:,jlev)+zdqdt(:)
         endwhere
       endif
!
      enddo
!
!*    compute final rain and snow (im m/s)
!
      dprc(:)=(zprc(:)+zprsc(:))*dp(:)/ga/1000.
      dprl(:)=(zprl(:)+zprsl(:))*dp(:)/ga/1000.
      dprs(:)=(zprsc(:)+zprsl(:))*dp(:)/ga/1000.
!
!*    add tendencies
!
      dqdt(:,1:NLEV)=dqdt(:,1:NLEV)+zdqdtl(:,1:NLEV)+zdqdts(:,1:NLEV)
      dtdt(:,1:NLEV)=dtdt(:,1:NLEV)+zdtdt(:,1:NLEV)
!
!*    franks diagnostics
!
      if(ndiaggp==1) then
       dgp3d(:,1:NLEV,10)=zdtdt(:,1:NLEV)
       dgp3d(:,1:NLEV,19)=zdqdtl(:,1:NLEV)+zdqdts(:,1:NLEV)
      endif
!
!*    entropy/energy diagnostics
!
      if(nenergy > 0) then
       denergy(:,14)=0.
       do jlev=1,NLEV
         denergy(:,14)=denergy(:,14)                                    &
     &                +zdtdt(:,jlev)                                    &
     &                *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
         if(nener3d > 0) then
          dener3d(:,jlev,14)=zdtdt(:,jlev)                              &
     &                   *acpd*(1.+adv*dq(:,jlev))*dp(:)/ga*dsigma(jlev)
         endif 
       enddo
      endif

      return
      end subroutine mkrain
