!     =================
!     SUBROUTINE OUTINI
!     =================
! Modified by the Vesper project, 2026-08-24 to 2026-09-05; see git history. GPL-2.0-or-later.
      subroutine outini
      use pumamod

!     Output has always 32 bit precision

      integer (kind=4) :: ihead(8)   ! header of first data set
      real    (kind=4) :: zsig(NUGP) ! first block contains settings

      call ntomin(nstep,nmin,nhour,nday,nmonth,nyear)

      ihead(1) = 333  ! ID for PUMA/PLASIM parameter block
      ihead(2) = 0
      ihead(3) = nday + 100 * nmonth + 10000 * nyear
      ihead(4) = 0
      ihead(5) = NLON
      ihead(6) = NLAT
      ihead(7) = NLEV
      ihead(8) = NTRU

!     The first data block with Code = 333 is used for transferring
!     planet properties to the postprocessor "burn"

      zsig(:)      = 0.0       ! initialize
      zsig(1:NLEV) = sigmah(:) ! vertical coordinate table
      zsig(NLEV+1) = m_days_per_year

      open  (40,file=plasim_output,form='unformatted')
      write (40) ihead(:)
      write (40) zsig(:)
      
      if (nsnapshot > 0) then
        open (140,file=plasim_snapshot,form='unformatted')
        write(140) ihead(:)
        write(140) zsig(:)
      endif
      
      if (nhcadence > 0) then
        open (141,file=plasim_hcadence,form='unformatted')
        write(141) ihead(:)
        write(141) zsig(:)
      endif
    
      return
      end
  
! !
!     ============================
!     SUBROUTINE HCOUTPUTINI
!     ============================
!
!     Set up output file
!    
      
      subroutine hcoutputini
      use pumamod
      use hurricanemod
 
!     Output has always 32 bit precision

      integer (kind=4) :: ihead(8)   ! header of first data set
      real    (kind=4) :: zsig(NUGP) ! first block contains settings

      call ntomin(nstep,nmin,nhour,nday,nmonth,nyear)

      ihead(1) = 333  ! ID for PUMA/PLASIM parameter block
      ihead(2) = 0
      ihead(3) = nday + 100 * nmonth + 10000 * nyear
      ihead(4) = 0
      ihead(5) = NLON
      ihead(6) = NLAT
      ihead(7) = NLEV
      ihead(8) = NTRU

!     The first data block with Code = 333 is used for transferring
!     planet properties to the postprocessor "burn"

      zsig(:)      = 0.0       ! initialize
      zsig(1:NLEV) = sigmah(:) ! vertical coordinate table
      zsig(NLEV+1) = m_days_per_year     
      
      write(hc_output,"(A17,I0.3)") "hurricane_output.",kstorms
      
      open(142,file=hc_output,form='unformatted')
      write(142) ihead(:)
      write(142) zsig(:)
      
      return
      end subroutine hcoutputini
!     ==================
!     SUBROUTINE WRITEGP
!     ==================

      subroutine writegp(kunit,pf,kcode,klev)
      use pumamod
      real :: pf(NHOR)
      real :: zf(NUGP)
      integer(kind=4) :: ihead(8)
      integer(kind=4) :: la(NPGP)
      real(kind=4) :: zmin
      real(kind=4) :: zsca
      real(kind=4) :: zzf(NUGP)

! We'll need to change how we write this header. It wants the timestep to translate to
! multiple months per year, and multiple days per year, as well as minutes and hours per
! day, which resets every day. There should be multiple days per year. It might make the
! most sense to rewrite ntomin.
      
      
      
      istep = nstep
      call ntomin(istep,nmin,nhour,nday,nmonth,nyear)

      ihead(1) = kcode
      ihead(2) = klev
      ihead(3) = nday + 100 * nmonth + 10000 * nyear
      ihead(4) = nmin + 100 * nhour
      ihead(5) = NLON
      ihead(6) = NLAT
      ihead(7) = nstep - nstep1
      ihead(8) = m_days_per_year

      call mpgagp(zf,pf,1)

      if (mypid == NROOT) then
         write (kunit) ihead
         zzf(:) = zf(:)
         write (kunit) zzf
      endif

      return
      end

!     ==================
!     SUBROUTINE WRITESP
!     ==================

      subroutine writesp(kunit,pf,kcode,klev,pscale,poff)
      use pumamod
      real :: pf(NRSP)
      integer(kind=4) :: ihead(8)
      integer(kind=4) :: la(NTP1+1:NCSP)
      real(kind=4) :: zf(NRSP)
      real(kind=4) :: za(NTP1+1)

      istep = nstep
      call ntomin(istep,nmin,nhour,nday,nmonth,nyear)

      ihead(1) = kcode
      ihead(2) = klev
      ihead(3) = nday + 100 * nmonth + 10000 * nyear
      ihead(4) = nmin + 100 * nhour
      ihead(5) = NRSP
      ihead(6) = 1
      ihead(7) = nstep - nstep1
      ihead(8) = m_days_per_year

!     normalize ECHAM compatible and scale to physical dimensions

      zf(:) = pf(:) * spnorm(1:NRSP) * pscale
      zf(1) = zf(1) + poff ! Add offset if necessary
!     ONLY NROOT WRITES. `writegp` has always guarded this and these did not,
!     which was invisible under MPI: every rank is its own process, unit 40 is
!     opened with a filename only on NROOT, and the other fifteen ranks' writes
!     land in a `fort.40` nobody reads -- one sits in every MPI run directory.
!     The threaded build is ONE process, so unit 40 is shared and all sixteen
!     threads interleave into the real output: the file carries a clean first
!     block and then a payload with no header, and pyburn stops on it. That is
!     world-bdh, and it is what "built, verified and never run" hides -- the
!     transform checks compare restarts and arrays, and never the output stream.
      if (mypid == NROOT) then
         write (kunit) ihead
         write (kunit) zf
      endif

      return
      end

!     ======================
!     SUBROUTINE WRITESCALAR
!     ======================

!     This will output a single scalar per timestep

      subroutine writescalar(kunit,pf,kcode)
      use pumamod
      real :: pf
      integer(kind=4) :: ihead(8)

      istep = nstep
      call ntomin(istep,nmin,nhour,nday,nmonth,nyear)

      ihead(1) = kcode
      ihead(2) = 0
      ihead(3) = nday + 100 * nmonth + 10000 * nyear
      ihead(4) = nmin + 100 * nhour
      ihead(5) = 1
      ihead(6) = 1
      ihead(7) = nstep - nstep1
      ihead(8) = m_days_per_year

!     ONLY NROOT WRITES. `writegp` has always guarded this and these did not,
!     which was invisible under MPI: every rank is its own process, unit 40 is
!     opened with a filename only on NROOT, and the other fifteen ranks' writes
!     land in a `fort.40` nobody reads -- one sits in every MPI run directory.
!     The threaded build is ONE process, so unit 40 is shared and all sixteen
!     threads interleave into the real output: the file carries a clean first
!     block and then a payload with no header, and pyburn stops on it. That is
!     world-bdh, and it is what "built, verified and never run" hides -- the
!     transform checks compare restarts and arrays, and never the output stream.
      if (mypid == NROOT) then
         write (kunit) ihead
         write (kunit) pf
      endif

      return
      end
      
!     ================
!     SUBROUTINE OUTSC
!     ================
!     !Output scalars of interest

      subroutine outsc
      use pumamod
      use radmod
      
      if (nlowio .eq. 0) then
        
        !True anomaly
        call writescalar(40,orbnu*180./PI,50)
        
        !Solar ecliptic longitude
        call writescalar(40,lambm*180./PI,51)
        
        !Solar declination
        call writescalar(40,zdeclf*180./PI,52)
        
        !Solar distance modulus
        call writescalar(40,1.0/sqrt(eccf),53)
        
        !Solar right ascension
        call writescalar(40,rasc*180./PI,54)
        
      else !low IO mode
        !True anomaly
        aorbnu = aorbnu/real(max(1,naccuout))
        call writescalar(40,aorbnu*180./PI,50)
        
        !Solar ecliptic longitude
        alambm = alambm/real(max(1,naccuout))
        call writescalar(40,alambm*180./PI,51)
        
        !Solar declination
        azdecl = azdecl/real(max(1,naccuout))
        call writescalar(40,azdecl*180./PI,52)
        
        !Solar distance modulus
        ardist = ardist/real(max(1,naccuout))
        call writescalar(40,ardist,53)
        
        !Solar right ascension
        arasc = arasc/real(max(1,naccuout))
        call writescalar(40,arasc*180./PI,54)
      endif
      
      return
      end
      
      
!     ================
!     SUBROUTINE OUTSP
!     ================

      subroutine outsp
      use pumamod

      
      if (nlowio .eq. 0) then
!       ************
!       * orograpy *
!       ************
       
        call writesp(40,so,129,0,CV*CV,0.)
       
!       ************
!       * pressure *
!       ************
       
        call writesp(40,sp,152,0,1.0,log(psurf))
       
!       ***************
!       * temperature *
!       ***************
       
        do jlev = 1 , NLEV
           call writesp(40,st(1,jlev),130,jlev,ct,t0(jlev) * ct)
        enddo
       
!       *********************
!       * specific humidity *
!       *********************
       
        if (nqspec == 1) then
           do jlev = 1 , NLEV
              call writesp(40,sqout(1,jlev),133,jlev,1.0,0.0)
           enddo
        endif
       
!       **************
!       * divergence *
!       **************
       
        do jlev = 1 , NLEV
           call writesp(40,sd(1,jlev),155,jlev,ww,0.0)
        enddo
       
!       *************
!       * vorticity *
!       *************
       
        do jlev = 1 , NLEV
           zsave = sz(3,jlev)
           sz(3,jlev) = sz(3,jlev) - plavor
           call writesp(40,sz(1,jlev),138,jlev,ww,0.0)
           sz(3,jlev) = zsave
        enddo

      else !Low-I/O mode
!       ************
!       * orograpy *
!       ************
        
        
!         write(nud,'("* nstep ",i6,"  *")') nstep
!         write(nud,*) real(max(1,naccuout))
!         write(nud,*) aaso(:)
        aaso(:) = aaso(:) / real(max(1,naccuout))
        call writesp(40,aaso,129,0,CV*CV,0.)
        
!       ************
!       * pressure *
!       ************
        
        aasp(:) = aasp(:) / real(max(1,naccuout))
        call writesp(40,aasp,152,0,1.0,log(psurf))
        
!       ***************
!       * temperature *
!       ***************
        
        do jlev = 1 , NLEV
           aast(:,jlev) = aast(:,jlev) / real(max(1,naccuout))
           call writesp(40,aast(1,jlev),130,jlev,ct,t0(jlev) * ct)
        enddo
        
!       *********************
!       * specific humidity *
!       *********************
        
        if (nqspec == 1) then
           do jlev = 1 , NLEV
              aasqout(:,jlev) = aasqout(:,jlev) / real(max(1,naccuout))
              call writesp(40,aasqout(1,jlev),133,jlev,1.0,0.0)
           enddo
        endif
        
!       **************
!       * divergence *
!       **************
        
        do jlev = 1 , NLEV
           aasd(:,jlev) = aasd(:,jlev) / real(max(1,naccuout))
           call writesp(40,aasd(1,jlev),155,jlev,ww,0.0)
        enddo
        
!       *************
!       * vorticity *
!       *************
        
        do jlev = 1 , NLEV
           aasz(:,jlev) = aasz(:,jlev) / real(max(1,naccuout))
           zsave = aasz(3,jlev)
           aasz(3,jlev) = aasz(3,jlev) - plavor
           call writesp(40,aasz(1,jlev),138,jlev,ww,0.0)
           aasz(3,jlev) = zsave
        enddo      
        
      
      endif
      
      return
      end


!     ================
!     SUBROUTINE OUTGP
!     ================

      subroutine outgp
      use pumamod
      use carbonmod
      use radmod
      use glaciermod
      use landmod

      if (nlowio .eq. 0) then
!       *********************
!       * specific humidity *
!       *********************
        
        if (nqspec == 0) then ! Semi Langrangian advection active
           do jlev = 1 , NLEV
              call writegp(40,dq(1,jlev),133,jlev)
           enddo
        endif
        
!       **********************************
!       * mixed-layer depth (from ocean) *
!       **********************************
        
        call writegp(40,dmld,110,0)
        
!       ***********************
!       * surface temperature *
!       ***********************
        
        call writegp(40,dt(1,NLEP),139,0)
        
!       ****************
!       * soil wetness *
!       ****************
        
        call writegp(40,dwatc,140,0)
        
!       **************
!       * snow depth *
!       **************
        
        call writegp(40,dsnow,141,0)
        
!       *********************
!       * aerosol mass mixing ratio (from aerocore) *
!       *********************
        
        if (l_aero > 0) then !
           do jlev = 1 , NLEV
              call writegp(40,mmr(:,jlev),410,jlev)
              call writegp(40,nrho(:,jlev),411,jlev)
           enddo
        endif
      
      else ! Low I/O mode
      
!       *********************
!       * specific humidity *
!       *********************
        
        if (nqspec == 0) then ! Semi Langrangian advection active
           do jlev = 1 , NLEV
              aadq(:,jlev) = aadq(:,jlev)/real(naccuout)
              call writegp(40,aadq(1,jlev),133,jlev)
           enddo
        endif
		
!       *********************
!       * aerosol mass mixing ratio (from aerocore) *
!       *********************
        if (l_aero > 0) then
           do jlev = 1, NLEV
              aammr(:,jlev) = aammr(:,jlev)/real(naccuout)
              call writegp(40,aammr(1,jlev),410,jlev)
              aanrho(:,jlev) = aanrho(:,jlev)/real(naccuout)
              call writegp(40,aanrho(1,jlev),411,jlev)
           enddo
        endif
        
!       **********************************
!       * mixed-layer depth (from ocean) *
!       **********************************
        
        aadmld(:) = aadmld(:)/real(naccuout)
        call writegp(40,aadmld,110,0)
        
!       ***********************
!       * surface temperature *
!       ***********************
        
!         thyng = SUM(aadt(:,NLEP))/NHOR/real(naccuout)
!         if (thyng .lt. 15.0) then
!            open(unit=79,file='surftemp_error.log',position='append',status='unknown')
!            write(79,*) nstep, thyng
!            write(79,*) aadt(1,NLEP),naccuout,dt(1,NLEP),mypid
!            close(79)
!         endif
        if (aadt(1,NLEP) .ne. dt(1,NLEP)) then
          do jlev=1,NLEP
            aadt(:,jlev) = aadt(:,jlev)/real(naccuout)
          enddo
        endif
!         thyng = SUM(aadt(:,NLEP))/NHOR
!         if (thyng .lt. 15.0) then
!            open(unit=79,file='surftemp_error.log',position='append',status='unknown')
!            write(79,*) nstep, thyng
!            write(79,*) aadt(1,NLEP),naccuout,dt(1,NLEP),mypid
!            close(79)
!         endif
        call writegp(40,aadt(1,NLEP),139,0)
        
!       ****************
!       * soil wetness *
!       ****************
        
        aadwatc(:) = aadwatc(:)/real(naccuout)
        call writegp(40,aadwatc,140,0)
        
!       **************
!       * snow depth *
!       **************
        
        aadsnow(:) = aadsnow(:)/real(naccuout)
        call writegp(40,aadsnow,141,0)
      
      endif
      
!     **********************
!     * large scale precip *
!     **********************

      aprl(:)=aprl(:)/real(naccuout)
      call writegp(40,aprl,142,0)

!     *********************
!     * convective precip *
!     *********************

      aprc(:)=aprc(:)/real(naccuout)
      call writegp(40,aprc,143,0)

!     *************
!     * snow fall *
!     *************

      aprs(:)=aprs(:)/real(naccuout)
      call writegp(40,aprs,144,0)

!     **********************
!     * sensible heat flux *
!     **********************

      ashfl(:)=ashfl(:)/real(naccuout)
      call writegp(40,ashfl,146,0)

!     ********************
!     * latent heat flux *
!     ********************

      alhfl(:)=alhfl(:)/real(naccuout)
      call writegp(40,alhfl,147,0)

      if (nlowio .eq. 0) then
      
!       ************************
!       * liquid water content *
!       ************************
     
        do jlev = 1 , NLEV
           call writegp(40,dql(1,jlev),161,jlev)
        enddo
     
!       *************
!       * u-star**3 *
!       *************
     
        call writegp(40,dust3,159,0)
     
      else !Low I/O mode
      
!       ************************
!       * liquid water content *
!       ************************
     
        do jlev = 1 , NLEV
           aadql(:,jlev) = aadql(:,jlev)/real(naccuout)
           call writegp(40,aadql(1,jlev),161,jlev)
        enddo
     
!       *************
!       * u-star**3 *
!       *************
     
        aadust3(:) = aadust3(:)/real(naccuout)
        call writegp(40,aadust3,159,0)
     
     endif
      
     
!     **********
!     * runoff *
!     **********

      aroff(:)=aroff(:)/real(naccuout)
      call writegp(40,aroff,160,0)

!     ************
!     * drainage *
!     ************
!
!     WORLD-P9QQ. The flux out of the base of the land column, the other half
!     of the partition the surface runoff above is one half of. Identically
!     zero under the default impermeable lower boundary; a code that no
!     product carries is what the ledger's `drainage` crossing was missing.

      adrain(:)=adrain(:)/real(naccuout)
      call writegp(40,adrain,231,0)

!     ***************
!     * cloud cover *
!     ***************

      if (nlowio .eq. 0) then
        do jlev = 1 , NLEV
          call writegp(40,dcc(1,jlev),162,jlev)
        enddo
      else
        do jlev = 1 , NLEV
          aadcc(:,jlev) = aadcc(:,jlev)/real(naccuout)
          call writegp(40,aadcc(1,jlev),162,jlev)
        enddo
      endif
      acc(:)=acc(:)/real(naccuout)
      call writegp(40,acc,164,0)

!     ***************************
!     * surface air temperature *
!     ***************************

      atsa(:)=atsa(:)/real(naccuout)
      call writegp(40,atsa,167,0)

!     ******************************
!     * surface temperature (accu) *
!     ******************************

      ats0(:)=ats0(:)/real(naccuout)
      call writegp(40,ats0,169,0)

      if (nlowio .eq. 0) then
      
!       *************************
!       * deep soil temperature *
!       *************************
      
        call writegp(40,dtd5,170,0)
      
!       *****************
!       * land sea mask *
!       *****************
      
        call writegp(40,dls,172,0)
      
!       *********************
!       * surface roughness *
!       *********************
      
        call writegp(40,dz0,173,0)
      
!       **********
!       * albedo *
!       **********
      
        call writegp(40,dalb,175,0)
        call writegp(40,dsalb(1,:),174,0)
        call writegp(40,dsalb(2,:),184,0)
        
      else
      
!       *************************
!       * deep soil temperature *
!       *************************
        
        aadtd5(:) = aadtd5(:)/real(naccuout)
        call writegp(40,aadtd5,170,0)
      
!       *****************
!       * land sea mask *
!       *****************
      
        aadls(:) = aadls(:)/real(naccuout)
        call writegp(40,aadls,172,0)
      
!       *********************
!       * surface roughness *
!       *********************
      
        aadz0(:) = aadz0(:)/real(naccuout)
        call writegp(40,aadz0,173,0)
      
!       **********
!       * albedo *
!       **********
      
        aadalb(:) = aadalb(:)/real(naccuout)
        aadsalb1(:) = aadsalb1(:)/real(naccuout)
        aadsalb2(:) = aadsalb2(:)/real(naccuout)
        call writegp(40,aadalb,175,0)
        call writegp(40,aadsalb1,174,0)
        call writegp(40,aadsalb2,184,0)
        
      endif

!     ***************************
!     * surface solar radiation *
!     ***************************

      assol(:)=assol(:)/real(naccuout)
      call writegp(40,assol,176,0)

!     ******************************************
!     * surface solar radiation downward, band *
!     ******************************************
!
!     WORLD-3QFZ. The two shortwave bands separately, at the surface, downward.
!     Their sum is the INCIDENT surface shortwave, which 176 does not carry:
!     176 is the net flux. The biosphere's PAR fraction is a surface quantity
!     and has been anchored on a top-of-atmosphere band ratio for want of these.

      afdsw1(:)=afdsw1(:)/real(naccuout)
      afdsw2(:)=afdsw2(:)/real(naccuout)
      call writegp(40,afdsw1,185,0)
      call writegp(40,afdsw2,186,0)

!     *****************************
!     * surface thermal radiation *
!     *****************************

      asthr(:)=asthr(:)/real(naccuout)
      call writegp(40,asthr,177,0)

!     ***********************
!     * top solar radiation *
!     ***********************

      atsol(:)=atsol(:)/real(naccuout)
      call writegp(40,atsol,178,0)

!     *************************
!     * top thermal radiation *
!     *************************

      atthr(:)=atthr(:)/real(naccuout)
      call writegp(40,atthr,179,0)

!     ************
!     * u-stress *
!     ************

      ataux(:)=ataux(:)/real(naccuout)
      call writegp(40,ataux,180,0)

!     *************
!     * v- stress *
!     *************

      atauy(:)=atauy(:)/real(naccuout)
      call writegp(40,atauy,181,0)

!     ***************
!     * evaporation *
!     ***************

      aevap(:)=aevap(:)/real(naccuout)
      call writegp(40,aevap,182,0)

!     *********************
!     * soil temperature *
!     *********************
      
      if (nlowio .eq. 0) then
        call writegp(40,dtsoil,183,0)
      else
        aadtsoil(:) = aadtsoil(:)/real(naccuout)
        call writegp(40,aadtsoil,183,0)
      endif
      
      
!     ***********************************
!     * maximum surface air temperature *
!     ***********************************

      call writegp(40,atsama,201,0)

!     ***********************************
!     * minimum surface air temperature *
!     ***********************************

      call writegp(40,atsami,202,0)

!     ********************
!     * top solar upward *
!     ********************

      atsolu(:)=atsolu(:)/real(naccuout)
      call writegp(40,atsolu,203,0)

!     ************************
!     * surface solar upward *
!     ************************

      assolu(:)=assolu(:)/real(naccuout)
      call writegp(40,assolu,204,0)

!     **************************
!     * surface thermal upward *
!     **************************

      asthru(:)=asthru(:)/real(naccuout)
      call writegp(40,asthru,205,0)

      if (nlowio .eq. 0) then
      
!       *******************************
!       * soil temperatures level 2-4 *
!       *******************************
       
        call writegp(40,dtd2,207,0)
        call writegp(40,dtd3,208,0)
        call writegp(40,dtd4,209,0)
       
!       *****************
!       * sea ice cover *
!       *****************
       
        call writegp(40,dicec,210,0)
       
!       *********************
!       * sea ice thickness *
!       *********************
       
        call writegp(40,diced,211,0)
       
!       ****************
!       * forest cover *
!       ****************
       
        call writegp(40,dforest,298,0)
       
      else
      
!       *******************************
!       * soil temperatures level 2-4 *
!       *******************************
        
        aadtd2(:) = aadtd2(:) / real(naccuout)
        aadtd3(:) = aadtd3(:) / real(naccuout)
        aadtd4(:) = aadtd4(:) / real(naccuout)
        
        call writegp(40,aadtd2,207,0)
        call writegp(40,aadtd3,208,0)
        call writegp(40,aadtd4,209,0)
       
!       *****************
!       * sea ice cover *
!       *****************
       
        aadicec(:) = aadicec(:) / real(naccuout)
        call writegp(40,aadicec,210,0)
       
!       *********************
!       * sea ice thickness *
!       *********************
       
        aadiced(:) = aadiced(:) / real(naccuout)
        call writegp(40,aadiced,211,0)
       
!       ****************
!       * forest cover *
!       ****************
       
        aadforest(:) = aadforest(:) / real(naccuout)
        call writegp(40,aadforest,298,0)
      
      endif
       
!     *************
!     * snow melt *
!     *************

      asmelt(:)=asmelt(:)/real(naccuout)
      call writegp(40,asmelt,218,0)

!     *********************
!     * snow depth change *
!     *********************

!       asndch(:)=asndch(:)/real(naccuout)
      call writegp(40,asndch,221,0)

!     ******************
!     * field capacity *
!     ******************
      if (nlowio .eq. 0) then
        call writegp(40,dwmax,229,0)
      else
        aadwmax(:) = aadwmax(:)/real(naccuout)
        call writegp(40,aadwmax,229,0)
      endif
        
        
!     *****************************************
!     * vertical integrated specific humidity *
!     *****************************************

      aqvi(:)=aqvi(:)/real(naccuout)
      call writegp(40,aqvi,230,0)

!     ****************
!     * glacier mask *
!     ****************

      if (nlowio .eq. 0) then
        call writegp(40,dglac,232,0)
      else
        aadglac(:) = aadglac(:) / real(naccuout)
        call writegp(40,aadglac,232,0)
      endif
        
!     *********************
!     ***   S I M B A   ***
!     *********************

      
      if (nveg > 0) then
        if (nlowio .eq. 0) then
          call vegsnapout(40)
        else
          call vegout
        endif
      endif

!     ***********************
!     * Ozone concentration *
!     ***********************

      if (nlowio .eq. 0) then
        do jlev = 1 , NLEV
           call writegp(40,dqo3(1,jlev),265,jlev)
        enddo
      else
        do jlev = 1 , NLEV
           aadqo3(:,jlev) = aadqo3(:,jlev)/real(naccuout)
           call writegp(40,aadqo3(1,jlev),265,jlev)
        enddo
      endif
      
!     ********************
!     * local weathering *
!     ********************

      aweathering(:) = aweathering(:)/real(naccuout)
      call writegp(40,aweathering,266,0)

      
      if (nlowio .eq. 0) then
!       ********************
!       * ground elevation *
!       ********************
       
        call writegp(40,groundoro,267,0)
       
!       *********************
!       * glacier elevation *
!       *********************
       
        call writegp(40,glacieroro,268,0)
       
        
!       *********************
!       *    net elevation  *
!       *********************
        netoro(:) = groundoro(:) + glacieroro(:)
        call writegp(40,netoro,269,0)
        
      else
!       ********************
!       * ground elevation *
!       ********************
        
        aagroundoro(:) = aagroundoro(:) / real(naccuout)
        call writegp(40,aagroundoro,267,0)
       
!       *********************
!       * glacier elevation *
!       *********************
       
        aaglacieroro(:) = aaglacieroro(:) / real(naccuout)
        call writegp(40,aaglacieroro,268,0)
       
        
!       *********************
!       *    net elevation  *
!       *********************
        netoro(:) = aagroundoro(:) + aaglacieroro(:)
        call writegp(40,netoro,269,0)
      
      endif
       
!     ********************
!     * Cos Solar Zenith *
!     ********************
         
      azmuz(:) = azmuz(:)/real(naccuout)   
      call writegp(40,azmuz,318,0)
      
!     *****************************
!     * Weatherable Precipitation *
!     *****************************
        
      asigrain(:) = asigrain(:)/real(naccuout)
      call writegp(40,asigrain,319,0)

!     ***********************
!     * Minimum Temperature *
!     ***********************
         
      call writegp(40,tempmin,320,0)

!     ***********************
!     * Maximum Temperature *
!     ***********************
         
      call writegp(40,tempmax,321,0)
      
      
      ! Hurricane fields
      if (nlowio .eq. 0) then
         !Convective Available Potential Energy at the surface
         call writegp(40,capen,322,0)
         !Level of neutral buoyancy
         call writegp(40,lnb,323,0)
         ! Tropospheric entropy deficit
         call writegp(40,chim,324,0)
         ! Tropospheric entropy deficit
         call writegp(40,laav,325,0)
         ! Maximum potential intensity 
         call writegp(40,mpoti,326,0)
         ! Ventilation index
         call writegp(40,venti,327,0)
         ! Ventilation-reduced Maximum Potential Intensity
         call writegp(40,vrmpi,328,0)
         ! Genesis Potential Index
         call writegp(40,gpi,329,0)
      else
         !Convective Available Potential Energy at the surface
         acapen(:) = acapen(:) / real(naccuout)
         call writegp(40,acapen,322,0)
         !Level of neutral buoyancy
         alnb(:) = alnb(:) / real(naccuout)
         call writegp(40,alnb,323,0)
         ! Tropospheric entropy deficit
         achim(:) = achim(:) / real(naccuout)
         call writegp(40,achim,324,0)
         ! Tropospheric entropy deficit
         alaav(:) = alaav(:) / real(naccuout)
         call writegp(40,alaav,325,0)
         ! Maximum potential intensity 
         ampoti(:) = ampoti(:) / real(naccuout)
         call writegp(40,ampoti,326,0)
         ! Ventilation index
         aventi(:) = aventi(:) / real(naccuout)
         call writegp(40,aventi,327,0)
         ! Ventilation-reduced Maximum Potential Intensity
         avrmpi(:) = avrmpi(:) / real(naccuout)
         call writegp(40,avrmpi,328,0)
         ! Genesis Potential Index
         agpi(:) = agpi(:) / real(naccuout)
         call writegp(40,agpi,329,0)
       endif
            
      return
      end

!     ==================
!     SUBROUTINE OUTDIAG
!     ==================

      subroutine outdiag
      use pumamod

!     *****************************************
!     * 2-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiagsp2d > 0 .and. mypid == NROOT) then
       do jdiag=1,ndiagsp2d
        jcode=NDIAGSP2D_CODE0+jdiag
        call writesp(40,dsp2d(1,jdiag),jcode,0,1.,0.0)
       enddo
      end if

!     *****************************************
!     * 3-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiagsp3d > 0 .and. mypid == NROOT) then
       do jdiag=1,ndiagsp3d
        jcode=NDIAGSP3D_CODE0+jdiag
        do jlev=1,NLEV
         call writesp(40,dsp3d(1,jlev,jdiag),jcode,jlev,1.,0.0)
        enddo
       enddo
      end if

!     *****************************************
!     * 2-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiaggp2d > 0) then
       do jdiag=1,ndiaggp2d
        jcode=NDIAGGP2D_CODE0+jdiag
        call writegp(40,dgp2d(1,jdiag),jcode,0)
       enddo
      end if

!     *****************************************
!     * 3-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiaggp3d > 0) then
       do jdiag=1,ndiaggp3d
        jcode=NDIAGGP3D_CODE0+jdiag
        do jlev=1,NLEV
         call writegp(40,dgp3d(1,jlev,jdiag),jcode,jlev)
        enddo
       enddo
      end if

!     ************************************************
!     * cloud forcing (clear sky fluxes) diagnostics *
!     ************************************************

      if(ndiagcf > 0) then
       call writegp(40,dclforc(1,1),101,0)
       call writegp(40,dclforc(1,2),102,0)
       call writegp(40,dclforc(1,3),103,0)
       call writegp(40,dclforc(1,4),104,0)
       call writegp(40,dclforc(1,5),105,0)
       call writegp(40,dclforc(1,6),106,0)
       call writegp(40,dclforc(1,7),107,0)
      end if

!     *************************************
!     * energy diagnostics if switched on *
!     *************************************

!     The 28 energy terms are written as MEANS over the output interval, like
!     every other field on this stream. They used to be written straight from
!     the live array, which made them instantaneous values at the output step
!     while `ashfl`, `alhfl`, `assol`, `asthr` and the rest -- the very fluxes
!     they have to be compared against -- were time means over the same
!     interval. Comparing them was comparing two different averages of two
!     different things, and the size of the error was measurable because one
!     pair is an algebraic identity: denergy(:,7) reduces to -dshfl exactly, and
!     under NLOWIO = 1 the two were 7.14% apart where under NLOWIO = 0 they are
!     0.15% apart. See exoplasim/notes/water-and-energy-closure.md.
!
!     naccuout is the same counter every other accumulator on this stream
!     divides by, so the terms now carry the same average as their comparands
!     under either I/O regime. Under NLOWIO = 0 it is 1 and this is a no-op.
!
!     The snapshot stream (snapshotdiag) is deliberately NOT changed: a snapshot
!     is an instantaneous value by definition, and that is what it should stay.
!
      if(nenergy > 0) then
       adenergy(:,:)=adenergy(:,:)/real(max(1,naccuout))
       do jdiag=1,28
        jcode=359+jdiag
        call writegp(40,adenergy(1,jdiag),jcode,0)
       enddo
      end if
      if(nener3d > 0) then
       adener3d(:,:,:)=adener3d(:,:,:)/real(max(1,naccuout))
       do jdiag=1,28
        jcode=459+jdiag
        do jlev=1,NLEV
         call writegp(40,adener3d(1,jlev,jdiag),jcode,jlev)
        enddo
       enddo
      end if
!
      return
      end


!     ======================
!     SUBROUTINE SNAPSHOTSP
!     ======================

      subroutine snapshotsp
      use pumamod

      
!       ************
!       * orograpy *
!       ************
       
        call writesp(140,so,129,0,CV*CV,0.)
       
!       ************
!       * pressure *
!       ************
       
        call writesp(140,sp,152,0,1.0,log(psurf))
       
!       ***************
!       * temperature *
!       ***************
       
        do jlev = 1 , NLEV
           call writesp(140,st(1,jlev),130,jlev,ct,t0(jlev) * ct)
        enddo
       
!       *********************
!       * specific humidity *
!       *********************
       
        if (nqspec == 1) then
           do jlev = 1 , NLEV
              call writesp(140,sqout(1,jlev),133,jlev,1.0,0.0)
           enddo
        endif
       
!       **************
!       * divergence *
!       **************
       
        do jlev = 1 , NLEV
           call writesp(140,sd(1,jlev),155,jlev,ww,0.0)
        enddo
       
!       *************
!       * vorticity *
!       *************
       
        do jlev = 1 , NLEV
           zsave = sz(3,jlev)
           sz(3,jlev) = sz(3,jlev) - plavor
           call writesp(140,sz(1,jlev),138,jlev,ww,0.0)
           sz(3,jlev) = zsave
        enddo

      
      return
      end

!     ======================
!     SUBROUTINE HCADENCESP
!     ======================

      subroutine hcadencesp(kunit)
      use pumamod

      integer, intent(in) :: kunit
      
!       ************
!       * orograpy *
!       ************
       
        call writesp(kunit,so,129,0,CV*CV,0.)
       
!       ************
!       * pressure *
!       ************
       
        call writesp(kunit,sp,152,0,1.0,log(psurf))
       
!       ***************
!       * temperature *
!       ***************
       
        do jlev = 1 , NLEV
           call writesp(kunit,st(1,jlev),130,jlev,ct,t0(jlev) * ct)
        enddo
       
!       *********************
!       * specific humidity *
!       *********************
       
        if (nqspec == 1) then
           do jlev = 1 , NLEV
              call writesp(kunit,sqout(1,jlev),133,jlev,1.0,0.0)
           enddo
        endif
       
!       **************
!       * divergence *
!       **************
       
        do jlev = 1 , NLEV
           call writesp(kunit,sd(1,jlev),155,jlev,ww,0.0)
        enddo
       
!       *************
!       * vorticity *
!       *************
       
        do jlev = 1 , NLEV
           zsave = sz(3,jlev)
           sz(3,jlev) = sz(3,jlev) - plavor
           call writesp(kunit,sz(1,jlev),138,jlev,ww,0.0)
           sz(3,jlev) = zsave
        enddo

      
      return
      end

!     =====================
!     SUBROUTINE SNAPSHOTGP
!     =====================

      subroutine snapshotgp
      use pumamod
      use carbonmod
      use radmod
      use glaciermod
      use landmod

!       *********************
!       * specific humidity *
!       *********************
        
        if (nqspec == 0) then ! Semi Langrangian advection active
           do jlev = 1 , NLEV
              call writegp(140,dq(1,jlev),133,jlev)
           enddo
        endif
        
!       *********************
!       * aerosol mmr *
!       *********************

        if (l_aero > 0) then
           do jlev = 1, NLEV
              call writegp(140,mmr(:,jlev),410,jlev)
              call writegp(140,nrho(:,jlev),411,jlev)
           enddo
        endif

!       **********************************
!       * mixed-layer depth (from ocean) *
!       **********************************
        
        call writegp(140,dmld,110,0)
        
!       ***********************
!       * surface temperature *
!       ***********************
        
        call writegp(140,dt(1,NLEP),139,0)
        
!       ****************
!       * soil wetness *
!       ****************
        
        call writegp(140,dwatc,140,0)
        
!       **************
!       * snow depth *
!       **************
        
        call writegp(140,dsnow,141,0)
     
      
!     **********************
!     * large scale precip *
!     **********************

      call writegp(140,dprl,142,0)

!     *********************
!     * convective precip *
!     *********************

      call writegp(140,dprc,143,0)

!     *************
!     * snow fall *
!     *************

      call writegp(140,dprs,144,0)

!     **********************
!     * sensible heat flux *
!     **********************

      call writegp(140,dshfl,146,0)

!     ********************
!     * latent heat flux *
!     ********************

      call writegp(140,dlhfl,147,0)

!       ************************
!       * liquid water content *
!       ************************
     
        do jlev = 1 , NLEV
           call writegp(140,dql(1,jlev),161,jlev)
        enddo
     
!       *************
!       * u-star**3 *
!       *************
     
        call writegp(140,dust3,159,0)
     
     
!     **********
!     * runoff *
!     **********

      call writegp(140,drunoff,160,0)

!     ************
!     * drainage *
!     ************

      call writegp(140,ddrain,231,0)

!     ***************
!     * cloud cover *
!     ***************

!         cl
        do jlev = 1 , NLEV
          call writegp(140,dcc(1,jlev),162,jlev)
        enddo
        
!         clt        
      call writegp(140,dcc(:,NLEP),164,0)
     

!     ***************************
!     * surface air temperature *
!     ***************************

      call writegp(140,dtsa,167,0)

!     ******************************
!     * surface temperature (accu) *
!     ******************************

      call writegp(140,dt(:,NLEP),169,0)

      
!       *************************
!       * deep soil temperature *
!       *************************
      
        call writegp(140,dtd5,170,0)
      
!       *****************
!       * land sea mask *
!       *****************
      
        call writegp(140,dls,172,0)
      
!       *********************
!       * surface roughness *
!       *********************
      
        call writegp(140,dz0,173,0)
      
!       **********
!       * albedo *
!       **********
      
        call writegp(140,dalb,175,0)
        call writegp(140,dsalb(1,:),174,0)
        call writegp(140,dsalb(2,:),184,0)
        

!     ***************************
!     * surface solar radiation *
!     ***************************

      call writegp(140,dswfl(:,NLEP),176,0)

!     ******************************************
!     * surface solar radiation downward, band *
!     ******************************************
!
!     WORLD-3QFZ. The two shortwave bands separately, at the surface, downward.
!     Their sum is the INCIDENT surface shortwave, which 176 does not carry:
!     176 is the net flux. The biosphere's PAR fraction is a surface quantity
!     and has been anchored on a top-of-atmosphere band ratio for want of these.

      call writegp(140,dfdsw1,185,0)
      call writegp(140,dfdsw2,186,0)

!     *****************************
!     * surface thermal radiation *
!     *****************************

      call writegp(140,dlwfl(:,NLEP),177,0)

!     ***********************
!     * top solar radiation *
!     ***********************

      call writegp(140,dswfl(:,1),178,0)

!     *************************
!     * top thermal radiation *
!     *************************

      call writegp(140,dlwfl(:,1),179,0)

!     ************
!     * u-stress *
!     ************

      call writegp(140,dtaux,180,0)

!     *************
!     * v- stress *
!     *************

      call writegp(140,dtauy,181,0)

!     ***************
!     * evaporation *
!     ***************

      call writegp(140,devap,182,0)

!     *********************
!     * soil temperature *
!     *********************
      
        call writegp(140,dtsoil,183,0)
      
      
!     ***********************************
!     * maximum surface air temperature *
!     ***********************************

      call writegp(140,atsama,201,0)

!     ***********************************
!     * minimum surface air temperature *
!     ***********************************

      call writegp(140,atsami,202,0)

!     ********************
!     * top solar upward *
!     ********************

      call writegp(140,dfu(:,1),203,0)

!     ************************
!     * surface solar upward *
!     ************************

      call writegp(140,dfu(:,NLEP),204,0)
      
!     ************************
!     * radiation level data *
!     ************************

      do jlev=1,NLEP
        call writegp(140,dfu(:,jlev),404,jlev)
        call writegp(140,dfd(:,jlev),405,jlev)
        call writegp(140,dftu(:,jlev),406,jlev)
        call writegp(140,dftd(:,jlev),407,jlev)
      enddo
      do jlev=1,NLEV
        call writegp(140,dtdtlwr(:,jlev)+dtdtswr(:,jlev),408,jlev)
        call writegp(140,dconv(:,jlev),409,jlev)
      enddo

!     **************************
!     * surface thermal upward *
!     **************************

      call writegp(140,dftu(:,NLEP),205,0)

!       *******************************
!       * soil temperatures level 2-4 *
!       *******************************
       
        call writegp(140,dtd2,207,0)
        call writegp(140,dtd3,208,0)
        call writegp(140,dtd4,209,0)
       
!       *****************
!       * sea ice cover *
!       *****************
       
        call writegp(140,dicec,210,0)
       
!       *********************
!       * sea ice thickness *
!       *********************
       
        call writegp(140,diced,211,0)
       
!       ****************
!       * forest cover *
!       ****************
       
        call writegp(140,dforest,298,0)
       
      
       
!     *************
!     * snow melt *
!     *************

      call writegp(140,dsmelt,218,0)

!     *********************
!     * snow depth change *
!     *********************

!       asndch(:)=asndch(:)/real(naccuout)
      call writegp(140,dsndch,221,0)

!     ******************
!     * field capacity *
!     ******************
        call writegp(140,dwmax,229,0)
        
        
!     *****************************************
!     * vertical integrated specific humidity *
!     *****************************************

      call writegp(140,dqvi,230,0)

!     ****************
!     * glacier mask *
!     ****************

      call writegp(140,dglac,232,0)
        
        
!     *********************
!     ***   S I M B A   ***
!     *********************

      
      if (nveg > 0) call vegsnapout(140)

!     ***********************
!     * Ozone concentration *
!     ***********************

        do jlev = 1 , NLEV
           call writegp(140,dqo3(1,jlev),265,jlev)
        enddo
      
!     ********************
!     * local weathering *
!     ********************

      call writegp(140,localweathering,266,0)

      
!       ********************
!       * ground elevation *
!       ********************
       
        call writegp(140,groundoro,267,0)
       
!       *********************
!       * glacier elevation *
!       *********************
       
        call writegp(140,glacieroro,268,0)
       
        
!       *********************
!       *    net elevation  *
!       *********************
        netoro(:) = groundoro(:) + glacieroro(:)
        call writegp(140,netoro,269,0)
        
       
!     ********************
!     * Cos Solar Zenith *
!     ********************
         
      call writegp(140,gmu0,318,0)
      
!     *****************************
!     * Weatherable Precipitation *
!     *****************************
      
      sigrain(:) = 0.
      where (dls(:) .gt. 0.5)
        where (dt(:,NLEP) .gt. 273.15)
          sigrain(:) = (dprc(:) + dprl(:))*8.64e7
        endwhere
      endwhere
      call writegp(140,sigrain,319,0)

!     NO TEMPERATURE EXTREMA HERE, AND THAT IS THE DECISION. `tempmin` and
!     `tempmax` are running extrema that `outaccu` extends every timestep and
!     only `outreset` clears, and `outreset` runs after `outgp` on the REGULAR
!     cadence. Written here they would cover (nstep mod nafter) timesteps: a
!     window that changes from record to record and is empty on the record after
!     a regular write. Every other field in this stream is an instantaneous
!     sample, which is what the stream is for, and a partial accumulation in that
!     shape is read as a sample and turned into a variance or a distribution over
!     a sawtooth of window lengths.
!     The extrema that mean something are the REGULAR stream's, over the whole
!     output window: codes 320 and 321 for the surface temperature and 201 and
!     202 for the near-surface air temperature. The instantaneous surface
!     temperature this stream does carry is `ts`, code 139. 201 and 202 were kept
!     out of the snapshot code list for this same reason under world-j0az, and
!     world-adxx took 320 and 321 out to match. Giving this stream its own
!     extrema instead would be a second pair of accumulators, a second reset and
!     a second pair of restart records, for a consumer that has not asked.
      
      ! Hurricane quantities
      !Convective Available Potential Energy at the surface
      call writegp(140,capen,322,0)
      !Level of neutral buoyancy
      call writegp(140,lnb,323,0)
      ! Tropospheric entropy deficit
      call writegp(140,chim,324,0)
      ! Tropospheric entropy deficit
      call writegp(140,laav,325,0)
      ! Maximum potential intensity 
      call writegp(140,mpoti,326,0)
      ! Ventilation index
      call writegp(140,venti,327,0)      
      ! Ventilation-reduced Maximum Potential Intensityreturn
      call writegp(140,vrmpi,328,0)
      ! Genesis Potential Index
      call writegp(140,gpi,329,0)
      
      return
      end
      
!     =====================
!     SUBROUTINE SNAPSHOTSC
!     =====================
!     !Output scalars of interest

      subroutine snapshotsc
      use pumamod
      use radmod
      
        !True anomaly
        call writescalar(140,orbnu*180./PI,50)
        
        !Solar ecliptic longitude
        call writescalar(140,lambm*180./PI,51)
        
        !Solar declination
        call writescalar(140,zdeclf*180./PI,52)
        
        !Solar distance modulus
        call writescalar(140,1.0/sqrt(eccf),53)
        
        !Solar right ascension
        call writescalar(140,rasc*180./PI,54)
      
      return
      end
      
!     =====================
!     SUBROUTINE HCADENCEGP
!     =====================

      subroutine hcadencegp(kunit)
      use pumamod
      use carbonmod
      use radmod
      use landmod
      use glaciermod
      
      integer, intent(in) :: kunit

!       *********************
!       * specific humidity *
!       *********************
        
        if (nqspec == 0) then ! Semi Langrangian advection active
           do jlev = 1 , NLEV
              call writegp(kunit,dq(1,jlev),133,jlev)
           enddo
        endif
        
!       **********************************
!       * mixed-layer depth (from ocean) *
!       **********************************
        
        call writegp(kunit,dmld,110,0)
        
!       ***********************
!       * surface temperature *
!       ***********************
        
        call writegp(kunit,dt(1,NLEP),139,0)
        
!       ****************
!       * soil wetness *
!       ****************
        
        call writegp(kunit,dwatc,140,0)
        
!       **************
!       * snow depth *
!       **************
        
!       Code 141, not `kunit`. The unit number stood in the code argument and
!       happened to be right on unit 141 and wrong on 142, where the snow depth
!       came out labelled as the snow depth's own unit. world-tsic.
        call writegp(kunit,dsnow,141,0)
     
      
!     **********************
!     * large scale precip *
!     **********************

      call writegp(kunit,dprl,142,0)

!     *********************
!     * convective precip *
!     *********************

      call writegp(kunit,dprc,143,0)

!     *************
!     * snow fall *
!     *************

      call writegp(kunit,dprs,144,0)

!     **********************
!     * sensible heat flux *
!     **********************

      call writegp(kunit,dshfl,146,0)

!     ********************
!     * latent heat flux *
!     ********************

      call writegp(kunit,dlhfl,147,0)

!       ************************
!       * liquid water content *
!       ************************
     
        do jlev = 1 , NLEV
           call writegp(kunit,dql(1,jlev),161,jlev)
        enddo
     
!       *************
!       * u-star**3 *
!       *************
     
        call writegp(kunit,dust3,159,0)
     
     
!     **********
!     * runoff *
!     **********

      call writegp(kunit,drunoff,160,0)

!     ************
!     * drainage *
!     ************

      call writegp(kunit,ddrain,231,0)

!     ***************
!     * cloud cover *
!     ***************

!         cl
        do jlev = 1 , NLEV
          call writegp(kunit,dcc(1,jlev),162,jlev)
        enddo
        
!         clt        
      call writegp(kunit,dcc(:,NLEP),164,0)
     

!     ***************************
!     * surface air temperature *
!     ***************************

      call writegp(kunit,dtsa,167,0)

!     ******************************
!     * surface temperature (accu) *
!     ******************************

      call writegp(kunit,dt(:,NLEP),169,0)

      
!       *************************
!       * deep soil temperature *
!       *************************
      
        call writegp(kunit,dtd5,170,0)
      
!       *****************
!       * land sea mask *
!       *****************
      
        call writegp(kunit,dls,172,0)
      
!       *********************
!       * surface roughness *
!       *********************
      
        call writegp(kunit,dz0,173,0)
      
!       **********
!       * albedo *
!       **********
      
        call writegp(kunit,dalb,175,0)
        call writegp(kunit,dsalb(1,:),174,0)
        call writegp(kunit,dsalb(2,:),184,0)
        

!     ***************************
!     * surface solar radiation *
!     ***************************

      call writegp(kunit,dswfl(:,NLEP),176,0)

!     ******************************************
!     * surface solar radiation downward, band *
!     ******************************************
!
!     WORLD-3QFZ. The two shortwave bands separately, at the surface, downward.
!     Their sum is the INCIDENT surface shortwave, which 176 does not carry:
!     176 is the net flux. The biosphere's PAR fraction is a surface quantity
!     and has been anchored on a top-of-atmosphere band ratio for want of these.

      call writegp(kunit,dfdsw1,185,0)
      call writegp(kunit,dfdsw2,186,0)

!     *****************************
!     * surface thermal radiation *
!     *****************************

      call writegp(kunit,dlwfl(:,NLEP),177,0)

!     ***********************
!     * top solar radiation *
!     ***********************

      call writegp(kunit,dswfl(:,1),178,0)

!     *************************
!     * top thermal radiation *
!     *************************

      call writegp(kunit,dlwfl(:,1),179,0)

!     ************
!     * u-stress *
!     ************

      call writegp(kunit,dtaux,180,0)

!     *************
!     * v- stress *
!     *************

      call writegp(kunit,dtauy,181,0)

!     ***************
!     * evaporation *
!     ***************

      call writegp(kunit,devap,182,0)

!     *********************
!     * soil temperature *
!     *********************
      
        call writegp(kunit,dtsoil,183,0)
      
      
!     ***********************************
!     * maximum surface air temperature *
!     ***********************************

      call writegp(kunit,atsama,201,0)

!     ***********************************
!     * minimum surface air temperature *
!     ***********************************

      call writegp(kunit,atsami,202,0)

!     ********************
!     * top solar upward *
!     ********************

      call writegp(kunit,dfu(:,1),203,0)

!     ************************
!     * surface solar upward *
!     ************************

      call writegp(kunit,dfu(:,NLEP),204,0)
      
!     ************************
!     * radiation level data *
!     ************************

      do jlev=1,NLEP
        call writegp(kunit,dfu(:,jlev),404,jlev)
        call writegp(kunit,dfd(:,jlev),405,jlev)
        call writegp(kunit,dftu(:,jlev),406,jlev)
        call writegp(kunit,dftd(:,jlev),407,jlev)
      enddo
      do jlev=1,NLEV
        call writegp(kunit,dtdtlwr(:,jlev)+dtdtswr(:,jlev),408,jlev)
        call writegp(kunit,dconv(:,jlev),409,jlev)
      enddo

!     **************************
!     * surface thermal upward *
!     **************************

      call writegp(kunit,dftu(:,NLEP),205,0)

!       *******************************
!       * soil temperatures level 2-4 *
!       *******************************
       
        call writegp(kunit,dtd2,207,0)
        call writegp(kunit,dtd3,208,0)
        call writegp(kunit,dtd4,209,0)
       
!       *****************
!       * sea ice cover *
!       *****************
       
        call writegp(kunit,dicec,210,0)
       
!       *********************
!       * sea ice thickness *
!       *********************
       
        call writegp(kunit,diced,211,0)
       
!       ****************
!       * forest cover *
!       ****************
       
        call writegp(kunit,dforest,298,0)
       
      
       
!     *************
!     * snow melt *
!     *************

      call writegp(kunit,dsmelt,218,0)

!     *********************
!     * snow depth change *
!     *********************

!       asndch(:)=asndch(:)/real(naccuout)
      call writegp(kunit,dsndch,221,0)

!     ******************
!     * field capacity *
!     ******************
        call writegp(kunit,dwmax,229,0)
        
        
!     *****************************************
!     * vertical integrated specific humidity *
!     *****************************************

      call writegp(kunit,dqvi,230,0)

!     ****************
!     * glacier mask *
!     ****************

      call writegp(kunit,dglac,232,0)
        

!     *********************
!     ***   S I M B A   ***
!     *********************

      
      if (nveg > 0) call vegsnapout(kunit)

!     ***********************
!     * Ozone concentration *
!     ***********************

        do jlev = 1 , NLEV
           call writegp(kunit,dqo3(1,jlev),265,jlev)
        enddo
      
!     ********************
!     * local weathering *
!     ********************

      call writegp(kunit,localweathering,266,0)

      
!       ********************
!       * ground elevation *
!       ********************
       
        call writegp(kunit,groundoro,267,0)
       
!       *********************
!       * glacier elevation *
!       *********************
       
        call writegp(kunit,glacieroro,268,0)
       
        
!       *********************
!       *    net elevation  *
!       *********************
        netoro(:) = groundoro(:) + glacieroro(:)
        call writegp(kunit,netoro,269,0)
        
       
!     ********************
!     * Cos Solar Zenith *
!     ********************
         
      call writegp(kunit,gmu0,318,0)
      
!     *****************************
!     * Weatherable Precipitation *
!     *****************************
!
!     THE INSTANTANEOUS RATE, NOT `asigrain`. world-tsic.
      sigrain(:) = 0.
      where (dls(:) .gt. 0.5)
        where (dt(:,NLEP) .gt. 273.15)
          sigrain(:) = (dprc(:) + dprl(:))*8.64e7
        endwhere
      endwhere
      call writegp(kunit,sigrain,319,0)

!     THIS STREAM IS A SAMPLE STREAM, AND THAT IS THE DECISION. world-tsic.
!
!     Every field it writes is the model's state at the step it is written on.
!     It carried three that were not: `asigrain` at 319, and `tempmin` and
!     `tempmax` at 320 and 321, which `outaccu` extends every timestep and only
!     `outreset` clears -- and `outreset` runs after `outgp` on the REGULAR
!     cadence. A high-cadence record therefore covered (nstep mod nafter)
!     timesteps: a window that changed from record to record and was empty on the
!     record after a regular write. 319 is written above as the instantaneous
!     rate `snapshotgp` computes, and the extrema are gone.
!
!     THE ALTERNATIVE WAS TO GIVE THE STREAM ITS OWN ACCUMULATION WINDOW, which
!     is a second accumulator set, a second reset on the high-cadence interval,
!     and a second pair of restart records for the partial window that interval
!     straddles. It buys extrema over a burst that lasts hcstartstep to
!     hcendstep, for a consumer that has not asked: the declared field list for
!     this stream is the winds DUST-5 wants (world-4vp). The extrema that mean
!     something are the REGULAR stream's, over the whole output window -- 320 and
!     321 for the surface temperature and 201 and 202 for the near-surface air
!     temperature -- and the instantaneous surface temperature this stream does
!     carry is `ts`, code 139.
!
!     Settled before the stream was ever turned on, which is why it cost nothing:
!     nhcadence and nwritehurricane are both 0 by default, this project does not
!     set either, and no product carries 319, 320 or 321 from unit 141 or 142.

      ! Hurricane quantities
      !Convective Available Potential Energy at the surface
      call writegp(kunit,capen,322,0)
      !Level of neutral buoyancy
      call writegp(kunit,lnb,323,0)
      ! Tropospheric entropy deficit
      call writegp(kunit,chim,324,0)
      ! Tropospheric entropy deficit
      call writegp(kunit,laav,325,0)
      ! Maximum potential intensity 
      call writegp(kunit,mpoti,326,0)
      ! Ventilation index
      call writegp(kunit,venti,327,0)      
      ! Ventilation-reduced Maximum Potential Intensityreturn
      call writegp(kunit,vrmpi,328,0)
      ! Genesis Potential Index
      call writegp(kunit,gpi,329,0)               
            
      return
      end
         
!     ==================
!     SUBROUTINE SNAPSHOTDIAG
!     ==================

      subroutine snapshotdiag
      use pumamod

!     *****************************************
!     * 2-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiagsp2d > 0 .and. mypid == NROOT) then
       do jdiag=1,ndiagsp2d
        jcode=NDIAGSP2D_CODE0+jdiag
        call writesp(140,dsp2d(1,jdiag),jcode,0,1.,0.0)
       enddo
      end if

!     *****************************************
!     * 3-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiagsp3d > 0 .and. mypid == NROOT) then
       do jdiag=1,ndiagsp3d
        jcode=NDIAGSP3D_CODE0+jdiag
        do jlev=1,NLEV
         call writesp(140,dsp3d(1,jlev,jdiag),jcode,jlev,1.,0.0)
        enddo
       enddo
      end if

!     *****************************************
!     * 2-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiaggp2d > 0) then
       do jdiag=1,ndiaggp2d
        jcode=NDIAGGP2D_CODE0+jdiag
        call writegp(140,dgp2d(1,jdiag),jcode,0)
       enddo
      end if

!     *****************************************
!     * 3-D diagnostic arrays, if switched on *
!     *****************************************

      if(ndiaggp3d > 0) then
       do jdiag=1,ndiaggp3d
        jcode=NDIAGGP3D_CODE0+jdiag
        do jlev=1,NLEV
         call writegp(140,dgp3d(1,jlev,jdiag),jcode,jlev)
        enddo
       enddo
      end if

!     ************************************************
!     * cloud forcing (clear sky fluxes) diagnostics *
!     ************************************************

      if(ndiagcf > 0) then
       call writegp(140,dclforc(1,1),101,0)
       call writegp(140,dclforc(1,2),102,0)
       call writegp(140,dclforc(1,3),103,0)
       call writegp(140,dclforc(1,4),104,0)
       call writegp(140,dclforc(1,5),105,0)
       call writegp(140,dclforc(1,6),106,0)
       call writegp(140,dclforc(1,7),107,0)
      end if

!     *************************************
!     * energy diagnostics if switched on *
!     *************************************

      if(nenergy > 0) then
       do jdiag=1,28
        jcode=359+jdiag
        call writegp(140,denergy(1,jdiag),jcode,0)
       enddo
      end if
      if(nener3d > 0) then
       do jdiag=1,28
        jcode=459+jdiag
        do jlev=1,NLEV
         call writegp(140,dener3d(1,jlev,jdiag),jcode,jlev)
        enddo
       enddo
      end if
!
      return
      end
      
     
!     ===================
!     SUBROUTINE OUTRESET
!     ===================

      subroutine outreset
      use pumamod
      use carbonmod
      use landmod
!
!     reset accumulated arrays and counter
!
      azmuz(:)=0.
      aprl(:)=0.
      aprc(:)=0.
      aprs(:)=0.
      aevap(:)=0.
      ashfl(:)=0.
      alhfl(:)=0.
      acc(:)=0.
      assol(:)=0.
      afdsw1(:)=0.
      afdsw2(:)=0.
      asthr(:)=0.
      atsol(:)=0.
      atthr(:)=0.
      assolu(:)=0.
      asthru(:)=0.
      atsolu(:)=0.
      ataux(:)=0.
      atauy(:)=0.
      aroff(:)=0.
      adrain(:)=0.
      asmelt(:)=0.
!       asndch(:)=0. !Let the net snow change keep accumulating
      aqvi(:)=0.
      atsa(:)=0.
      ats0(:)=0.
      atsami(:)=1.E10
      atsama(:)=0.
      aweathering(:) = 0.
      
      asigrain(:) = 0.
      tempmax(:) = 0.
      tempmin(:) = 1.0e3
      
      if (nlowio > 0) then
        aorbnu = 0.
        alambm = 0.
        azdecl = 0.
        ardist = 0.
        arasc = 0.
      
        aaso(:)  = 0.
        aasp(:)  = 0.
        do j=1,NLEV
          aast(:,j)    = 0.
          aasqout(:,j) = 0.
          aasd(:,j)    = 0.
          aasz(:,j)    = 0.
          aadqo3(:,j)  = 0.
        enddo
        do j=1,NLEP
          aadq(:,j)  = 0.
          aammr(:,j) = 0.
          aanrho(:,j) = 0.
          aadt(:,j)  = 0.
          aadql(:,j) = 0.
          aadcc(:,j) = 0.
        enddo
        aadmld(:)       = 0.
        aadwatc(:)      = 0.
        aadsnow(:)      = 0.
        aadust3(:)      = 0.
        aadtd5(:)       = 0.
        aadls(:)        = 0.
        aadz0(:)        = 0.
        aadalb(:)       = 0.
        aadsalb1(:)     = 0.
        aadsalb2(:)     = 0.
        aadtsoil(:)     = 0.
        aadtd2(:)       = 0.
        aadtd3(:)       = 0.
        aadtd4(:)       = 0.
        aadicec(:)      = 0.
        aadiced(:)      = 0.
        aadforest(:)    = 0.
        aadwmax(:)      = 0.
        aadglac(:)      = 0.
        aagroundoro(:)  = 0.
        aaglacieroro(:) = 0.
        
        agpi(:)   = 0.
        aventi(:) = 0.
        alaav(:)  = 0.
        ampoti(:) = 0.
        avrmpi(:) = 0.
        acapen(:) = 0.
        alnb(:)   = 0.
        achim(:)  = 0.

      endif
      
      naccuout=0

!     ************************************************
!     * cloud forcing (clear sky fluxes) diagnostics *
!     ************************************************

      if(ndiagcf > 0) then
       dclforc(:,:)=0.
      end if

!     **************************************
!     * energy diagnostics if switched on *
!     **************************************
!
!     CARRIED ACROSS A RESTART like every other accumulator here, world-5qy.
!     A RUN DOES NOT END ON AN OUTPUT BOUNDARY: every restart this project has
!     written holds a mid-window naccuout -- 90 of an NSTPW of 160, 134 of 240 --
!     so the window these two accumulate over straddles the restart exactly as
!     the rest of the set's does, and leaving them out divided a resumed part
!     window by a whole one on the first output record after every resume.
!     `epilog` writes them where they are allocated and `read_atmos_restart`
!     asks for them by name, so a rebuilt binary does not refuse a restart that
!     predates them: it discards the partial interval and says so.
!
      if(nenergy > 0) then
       adenergy(:,:)=0.
      end if
      if(nener3d > 0) then
       adener3d(:,:,:)=0.
      end if
!
      return
      end

!     ==================
!     SUBROUTINE OUTACCU
!     ==================

      subroutine outaccu
      use pumamod
      use carbonmod
      use radmod
      use glaciermod
      use landmod
!
!     accumulate diagnostic arrays
!

      where (dls(:) .gt. 0.5) !weatherable precipitation
         where (dt(:,NLEP) .gt. 273.15)
            asigrain(:)=asigrain(:)+(dprl(:)+dprc(:))*8.64e7 ![mm/day]
         endwhere
      endwhere
      do i=1,NHOR
        tempmax(i) = MAX(tempmax(i),dt(i,NLEP))
        tempmin(i) = MIN(tempmin(i),dt(i,NLEP))
      enddo
      
      aprl(:)=aprl(:)+dprl(:)
      aprc(:)=aprc(:)+dprc(:)
      aprs(:)=aprs(:)+dprs(:)
      aevap(:)=aevap(:)+devap(:)
      ashfl(:)=ashfl(:)+dshfl(:)
      alhfl(:)=alhfl(:)+dlhfl(:)
      acc(:)=acc(:)+dcc(:,NLEP)
      assol(:)=assol(:)+dswfl(:,NLEP)
      afdsw1(:)=afdsw1(:)+dfdsw1(:)
      afdsw2(:)=afdsw2(:)+dfdsw2(:)
      asthr(:)=asthr(:)+dlwfl(:,NLEP)
      atsol(:)=atsol(:)+dswfl(:,1)
      atthr(:)=atthr(:)+dlwfl(:,1)
      assolu(:)=assolu(:)+dfu(:,NLEP)
      asthru(:)=asthru(:)+dftu(:,NLEP)
      atsolu(:)=atsolu(:)+dfu(:,1)
      ataux(:)=ataux(:)+dtaux(:)
      atauy(:)=atauy(:)+dtauy(:)
      aroff(:)=aroff(:)+drunoff(:)
      adrain(:)=adrain(:)+ddrain(:)
      asmelt(:)=asmelt(:)+dsmelt(:)
      asndch(:)=asndch(:)+dsndch(:)
      aqvi(:)=aqvi(:)+dqvi(:)
      atsa(:)=atsa(:)+dtsa(:)
      ats0(:)=ats0(:)+dt(:,NLEP)
      atsami(:)=AMIN1(atsami(:),dtsa(:))
      atsama(:)=AMAX1(atsama(:),dtsa(:))
      aweathering(:)=aweathering(:)+localweathering(:)
      azmuz(:) = azmuz(:)+gmu0(:)

      if (nlowio > 0) then
      
        aorbnu = aorbnu + orbnu
        alambm = alambm + lambm
        azdecl = azdecl + zdeclf
        ardist = ardist + 1.0/sqrt(eccf)
        arasc = arasc + rasc
      
        aaso(:) = aaso(:) + so(:)        
        aasp(:) = aasp(:) + sp(:)
        do j=1,NLEV
          aast(:,j)    = aast(:,j)    + st(:,j)        
          aasqout(:,j) = aasqout(:,j) + sqout(:,j)     
          aasd(:,j)    = aasd(:,j)    + sd(:,j)        
          aasz(:,j)    = aasz(:,j)    + sz(:,j) 
          aadqo3(:,j)  = aadqo3(:,j)  + dqo3(:,j)   
        enddo
        do j=1,NLEP
          aadq(:,j)  = aadq(:,j)  + dq(:,j)
          aammr(:,j) = aammr(:,j) + mmr(:,j)  
          aanrho(:,j) = aanrho(:,j) + nrho(:,j)
          aadt(:,j)  = aadt(:,j)  + dt(:,j)     
          aadql(:,j) = aadql(:,j) + dql(:,j)     
          aadcc(:,j) = aadcc(:,j) + dcc(:,j)            
        enddo
        aadmld(:)       = aadmld(:)       + dmld(:)     
        aadwatc(:)      = aadwatc(:)      + dwatc(:)     
        aadsnow(:)      = aadsnow(:)      + dsnow(:)       
        aadust3(:)      = aadust3(:)      + dust3(:)         
        aadtd5(:)       = aadtd5(:)       + dtd5(:)      
        aadls(:)        = aadls(:)        + dls(:)       
        aadz0(:)        = aadz0(:)        + dz0(:)       
        aadalb(:)       = aadalb(:)       + dalb(:)
        aadsalb1(:)     = aadsalb1(:)     + dsalb(1,:)
        aadsalb2(:)     = aadsalb2(:)     + dsalb(2,:)
        aadtsoil(:)     = aadtsoil(:)     + dtsoil(:)    
        aadtd2(:)       = aadtd2(:)       + dtd2(:)      
        aadtd3(:)       = aadtd3(:)       + dtd3(:)      
        aadtd4(:)       = aadtd4(:)       + dtd4(:)      
        aadicec(:)      = aadicec(:)      + dicec(:)     
        aadiced(:)      = aadiced(:)      + diced(:)     
        aadforest(:)    = aadforest(:)    + dforest(:)   
        aadwmax(:)      = aadwmax(:)      + dwmax(:)     
        aadglac(:)      = aadglac(:)      + dglac(:)       
        aagroundoro(:)  = aagroundoro(:)  + groundoro(:) 
        aaglacieroro(:) = aaglacieroro(:) + glacieroro(:)
        
        agpi(:)   = agpi(:)   + gpi(:)  
        aventi(:) = aventi(:) + venti(:)
        alaav(:)  = alaav(:)  + laav(:) 
        ampoti(:) = ampoti(:) + mpoti(:)
        avrmpi(:) = avrmpi(:) + vrmpi(:)
        acapen(:) = acapen(:) + capen(:)
        alnb(:)   = alnb(:)   + lnb(:)  
        achim(:)  = achim(:)  + chim(:) 
      
      endif

!     **************************************
!     * energy diagnostics if switched on *
!     **************************************

      if(nenergy > 0) then
       adenergy(:,:)=adenergy(:,:)+denergy(:,:)
      end if
      if(nener3d > 0) then
       adener3d(:,:,:)=adener3d(:,:,:)+dener3d(:,:,:)
      end if

      naccuout=naccuout+1
!
      return
      end

!     ==================
!     SUBROUTINE ECOINI
!     ==================
!
!     THE ECOLOGICAL STREAM. EFOR-2.
!
!     A second output stream, written at the interval an ecological consumer
!     integrates over rather than at the interval a climate diagnostic wants.
!     It exists because both alternatives are bad: accepting a twelve-bin
!     seasonal reduction as weather, or writing the model's whole raw payload
!     every timestep, which is about 15 GB per T42 orbit.
!
!     WHAT IT WRITES is the field set
!     biosphere/notes/ecological-forcing-field-contract.md declares, in that
!     document's units and with this model's own signs: upward fluxes are
!     negative, so ecoswu, ecolwu and ecoevap come out at or below zero and the
!     incident shortwave is a field of its own rather than something a consumer
!     reconstructs from the net term and an albedo.
!
!     THREE THINGS IT DOES NOT DO, each of them the point of a separate stream:
!     it does not carry the three-dimensional state, it does not sample
!     instantaneously, and it does not leave a consumer to infer an interval
!     from a record number. The interval is a whole number of timesteps,
!     declared, and its bounds are written with every block.
!
      subroutine ecoini
      use pumamod

      integer (kind=4) :: ihead(8)   ! header of first data set
      real    (kind=4) :: zsig(NUGP) ! first block contains settings

      call ntomin(nstep,nmin,nhour,nday,nmonth,nyear)

      ihead(1) = 333  ! ID for PUMA/PLASIM parameter block
      ihead(2) = 0
      ihead(3) = nday + 100 * nmonth + 10000 * nyear
      ihead(4) = 0
      ihead(5) = NLON
      ihead(6) = NLAT
      ihead(7) = NLEV
      ihead(8) = NTRU

      zsig(:)      = 0.0
      zsig(1:NLEV) = sigmah(:)
      zsig(NLEV+1) = m_days_per_year

      open  (143,file=plasim_eco,form='unformatted')
      write (143) ihead(:)
      write (143) zsig(:)

      return
      end

!     ====================
!     SUBROUTINE ECOACCU
!     ====================
!
!     Accumulate the ecological stream. Called every timestep, by every thread,
!     beside outaccu.
!
      subroutine ecoaccu
      use pumamod
      use radmod

      aecotas(:)  = aecotas(:)  + dtsa(:)
      aecots(:)   = aecots(:)   + dt(:,NLEP)
      aecops(:)   = aecops(:)   + dp(:)
      aecohus(:)  = aecohus(:)  + dq(:,NLEV)
!     WIND SPEED, not the speed of the mean wind. The two differ whenever the
!     wind turns within an interval, always in the same direction, and no
!     postprocessing of a mean vector can recover the difference. This is the
!     whole reason the stream carries a wind at all: `spd` in the regular
!     product is |mean vector| at model levels. world-1qxu.
      aecowind(:) = aecowind(:) + sqrt(du(:,NLEV)*du(:,NLEV)                &
     &                               + dv(:,NLEV)*dv(:,NLEV))
      aecoswd(:)  = aecoswd(:)  + dfd(:,NLEP)
      aecoswu(:)  = aecoswu(:)  + dfu(:,NLEP)
      aecoswn(:)  = aecoswn(:)  + dswfl(:,NLEP)
      aecolwn(:)  = aecolwn(:)  + dlwfl(:,NLEP)
      aecolwu(:)  = aecolwu(:)  + dftu(:,NLEP)
      aecoczen(:) = aecoczen(:) + gmu0(:)
!     TWO CROSS-CUTTING PARTITIONS OF ONE TOTAL, and the stream carries the
!     total plus one member of each. dprc and dprl each span both phases and
!     dprs spans both processes (rainmod.f90), so prl + prc + prsn double counts
!     the snow. A consumer takes rain as total minus snow and large-scale as
!     total minus convective.
      aecopr(:)   = aecopr(:)   + dprl(:) + dprc(:)
      aecoprsn(:) = aecoprsn(:) + dprs(:)
      aecoprc(:)  = aecoprc(:)  + dprc(:)
      aecoevap(:) = aecoevap(:) + devap(:)

!     Extrema of dtsa AND of dt(:,NLEP), named apart. The regular stream's maxt
!     and mint are extrema of the second while its tas is a mean of the first,
!     and a consumer cannot tell from the product which variable it has.
      aecotasmx(:) = MAX(aecotasmx(:),dtsa(:))
      aecotasmn(:) = MIN(aecotasmn(:),dtsa(:))
      aecotsmx(:)  = MAX(aecotsmx(:),dt(:,NLEP))
      aecotsmn(:)  = MIN(aecotsmn(:),dt(:,NLEP))

      naccueco = naccueco + 1

      return
      end

!     ==================
!     SUBROUTINE ECOGP
!     ==================
!
!     Write one ecological interval and its bounds. Called by every thread,
!     because writegp and writescalar gather across them.
!
      subroutine ecogp
      use pumamod
!     radmod for `orbnu`. The true anomaly lives in radmod and not in pumamod,
!     so the interval record cannot be written without it; `outsc` in this same
!     file takes code 50 from the same module for the same reason.
      use radmod

      real :: zwork(NHOR)
      real :: zn

      zn = real(max(1,naccueco))

!     THE INTERVAL, FIRST AND EXPLICITLY. Absolute seconds at the start and the
!     end of the block, and its duration, from the model's own step counter
!     rather than from a record index. A consumer that infers an interval from
!     a record number cannot tell a missing block from a short one, and the
!     acceptance check the forcing artifact is subject to is exactly that
!     distinction.
!     nstep+1 AND NOT nstep. The step whose index is nstep has just been
!     integrated -- plasim.f90 increments the counter further down the loop --
!     so the state it contributed is valid at the END of that step, at
!     (nstep+1)*deltsec. Labelling the block [nstep-naccueco, nstep] instead
!     gives intervals that still tile without gap or overlap and are every one
!     of them one timestep early, which is a defect no closure check can see.
      call writescalar(143,real(nstep+1-naccueco)*deltsec,600)
      call writescalar(143,real(nstep+1)*deltsec,601)
      call writescalar(143,real(naccueco)*deltsec,602)

!     THE ORBITAL POSITION, WITH THE BOUNDS AND NOT ACROSS STREAMS. The interval
!     bounds fix where the block sits on the model's own clock; they do not fix
!     where it sits on the orbit, because the orbit is eccentric and true anomaly
!     is not linear in absolute time. Local solar phase IS linear in it -- the
!     rotation is uniform -- so the forcing contract derives that one from the
!     bounds and declares it derived, and carries this one because it cannot.
!     The alternative is reading code 50 off unit 40 and matching an ecological
!     interval against the regular stream's own cadence by position, which is
!     exactly the cross-stream inference the explicit bounds exist to refuse.
!     `orbnu` is radmod's true anomaly in radians, set in `solang` from the
!     fractional day of step `nstep`; degrees here to match code 50, which is the
!     only other place the model publishes it. It is the anomaly at the LAST
!     timestep the block accumulated, so it lies inside [600,601] rather than on
!     either bound: `solang` labels step `nstep` by `nstep`, while the state that
!     step contributed is valid at `nstep+1`. Over a default interval of one
!     absolute day the offset is one timestep of arc, and naming which instant it
!     is costs nothing while leaving it unnamed cannot be recovered later.
      call writescalar(143,orbnu*180./PI,603)

!     Duration-weighted means. Every timestep is the same length, so the count
!     is the weight.
      zwork(:) = aecotas(:)  / zn
      call writegp(143,zwork,610,0)
      zwork(:) = aecots(:)   / zn
      call writegp(143,zwork,611,0)
      zwork(:) = aecops(:)   / zn
      call writegp(143,zwork,612,0)
      zwork(:) = aecohus(:)  / zn
      call writegp(143,zwork,613,0)
      zwork(:) = aecowind(:) / zn
      call writegp(143,zwork,614,0)
      zwork(:) = aecoswd(:)  / zn
      call writegp(143,zwork,615,0)
      zwork(:) = aecoswu(:)  / zn
      call writegp(143,zwork,616,0)
      zwork(:) = aecoswn(:)  / zn
      call writegp(143,zwork,617,0)
      zwork(:) = aecolwn(:)  / zn
      call writegp(143,zwork,618,0)
      zwork(:) = aecolwu(:)  / zn
      call writegp(143,zwork,619,0)
      zwork(:) = aecoczen(:) / zn
      call writegp(143,zwork,620,0)

!     Mean RATES over the interval, in the model's own m/s. Left as rates and
!     not turned into depths here: the depth is the rate times the interval,
!     the interval is written above, and the producer converting once is what
!     stops a consumer converting twice.
      zwork(:) = aecopr(:)   / zn
      call writegp(143,zwork,621,0)
      zwork(:) = aecoprsn(:) / zn
      call writegp(143,zwork,622,0)
      zwork(:) = aecoprc(:)  / zn
      call writegp(143,zwork,623,0)
      zwork(:) = aecoevap(:) / zn
      call writegp(143,zwork,624,0)

!     Extrema, undivided.
      call writegp(143,aecotasmx,625,0)
      call writegp(143,aecotasmn,626,0)
      call writegp(143,aecotsmx,627,0)
      call writegp(143,aecotsmn,628,0)

      return
      end

!     ====================
!     SUBROUTINE ECORESET
!     ====================
!
!     Start a clean ecological interval. The extrema take sentinels rather than
!     zero, and restart_schema.py's `model_reset` column is where that fact is
!     held against this routine.
!
      subroutine ecoreset
      use pumamod

      aecotas(:)  = 0.
      aecots(:)   = 0.
      aecops(:)   = 0.
      aecohus(:)  = 0.
      aecowind(:) = 0.
      aecoswd(:)  = 0.
      aecoswu(:)  = 0.
      aecoswn(:)  = 0.
      aecolwn(:)  = 0.
      aecolwu(:)  = 0.
      aecoczen(:) = 0.
      aecopr(:)   = 0.
      aecoprsn(:) = 0.
      aecoprc(:)  = 0.
      aecoevap(:) = 0.
      aecotasmx(:) = -1.0e3
      aecotasmn(:) =  1.0e3
      aecotsmx(:)  = -1.0e3
      aecotsmn(:)  =  1.0e3
      naccueco = 0

      return
      end
