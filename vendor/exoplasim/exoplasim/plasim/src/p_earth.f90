!***********************************!
! Earth module for Planet Simulator !
!***********************************!
! Modified by the Vesper project, 2026-08-24 to 2026-08-25; see git history. GPL-2.0-or-later.
subroutine planet_ini
use radmod           ! Includes pumamod

logical :: lex

! Preset parameters may be changed using the namelist

namelist /planet_nl/ nfixorb, eccen, mvelp, obliq  &
                , meananom0, rotspd, sidereal_day  &
                , solar_day, sidereal_year, tropical_year &
                , akap, alr, alv, als, gascon, ra1, ra2, ra4, tmelt &
                , ra1i, ra2i, ra4i &
                , pnu, ga, plarad, ngenkeplerian, oroscale &
                , gsol0 &
                , yplanet

yplanet = "Earth"    ! Planet name
! INERT, like tropical_year below: assigned in all three planet modules and read
! nowhere in plasim/src. world-cwu.
nplanet = 3          ! 3rd. stone from the sun

! *********
! Astronomy
! *********

eccen         =     0.016715  ! Eccentricity (AMIP-II value)
mvelp         =   102.7       ! Longitude of perihelion
obliq         =    23.441     ! Obliquity [deg] (AMIP-II)
rotspd        =     1.0       ! Rotation speed (factor)
sidereal_day  =    86164.0916 !      23h 56m 04s
solar_day     =    86400.0    !      24h 00m 00s
sidereal_year = 31558149.0    ! 365d 06h 09m 09s
! INERT. Set here, broadcast at plasim.f90:375, and consumed nowhere in the
! source CMakeLists.txt compiles -- checked case-insensitively across the whole
! of plasim/src. Recorded because a reader auditing the planet configuration
! cannot otherwise tell it from a live value. world-cwu.
tropical_year = 31556956.0    ! 365d 05h 49m 16s
meananom0     = -2.9589       ! Jan 1

! **********
! Atmosphere
! **********

! LIVE, all three, and all three are Earth's. They are fallbacks, not
! constants: this project writes AKAP, ALR and GASCON into planet_namelist and
! the namelist read below overrides them.
!   akap feeds acpd = gascon/akap at plasim.f90, so it sets the specific heat of
!     dry air and must be derived beside whatever gascon is. world-cwu.
!   alr builds the cold-start temperature profile in setzt, eleven uses, plus
!     four in guimod. A lowercase grep misses them; the uses are uppercase and
!     that is what once had it recorded as inert. world-wmw.
akap    =   0.286     ! Kappa (Poisson constant R/Cp)
alr     =   0.0065    ! Lapse rate
gascon  = 287.0       ! Gas constant
ra1     = 610.78      ! Parameter for Magnus-Teten-Formula
ra2     =  17.2693882 ! for saturation vapor pressure
ra4     =  35.86      ! over liquid water
! LIVE and NAMELIST-SETTABLE. These three set the modelled water's
! thermodynamics: alv and als are the latent heats the condensation schemes
! switch between at tmelt (rainmod.f90, fluxmod.f90), and tmelt is also the
! freezing point every soil, snow, sea and ice routine tests against. The values
! here are Earth's H2O and are the same ones plasimmod.f90 declares, so this
! block changes nothing on its own; it puts them where a planet is configured
! and in planet_nl, which is what makes them settable at all. Because all three
! are threadprivate and only NROOT reads the namelist, plasim.f90 broadcasts
! them beside akap and alr. world-58v.
alv     = 2.5008E6    ! Latent heat of vaporization [J/kg]
als     = 2.8345E6    ! Latent heat of sublimation [J/kg]
tmelt   = 273.16      ! Melting point (H2O) [K]
ra1i    = 610.66      ! and the same formula
ra2i    =  21.875     ! for saturation vapor pressure
ra4i    =   7.65      ! over ice

! ********
! Numerics
! ********

pnu     = 0.1        ! Time filter constant

! *******
! Physics
! *******

ga            =       9.80665 ! Gravity (mean on NN)
plarad        = 6371220.0     ! Radius

! oroscale scales the orography read from the surface file. It belongs to
! planet_nl and to no other group because it has to be SET BEFORE IT IS USED:
! planet_ini is the only namelist read that happens before surface_ini, and
! both readers of oroscale -- surfmod's scaling of doro and glacierini's
! scaling of the staged field where it enters the model -- run inside
! surface_ini. It was in no namelist at all, so the documented
! configure(orography=) wrote a name landmod_nl does not declare, and
! landmod's bare read would have aborted the run. world-vv4.
! Both readers are on the COLD PATH ONLY, and that is load bearing: ExoPlaSim
! invokes the executable once per orbit, so a scaling applied outside a
! nrestart == 0 branch is applied again on every invocation and compounds.
! world-6qee.
oroscale      =       1.0     ! Orography scaling

! *********
! Radiation
! *********

gsol0         = 1365.0     ! Solar constant

! ********
! Namelist
! ********

if (mypid == NROOT) then
   inquire(file=planet_namelist,exist=lex)
   if (lex) then
      open (nut,file=planet_namelist)
      read (nut,planet_nl)
      close(nut)
   endif
   write(nud,'(/,"****************************************")')
   write(nud,'("* planet_nl from    <",a16,"> *")') planet_namelist
   write(nud,'("****************************************")')
   write(nud,planet_nl)

endif ! (mypid == NROOT)

return
end


subroutine print_planet
use radmod

! EVERY ROW IS THIS RUN'S OWN STATE. world-1o4.
!
! This table used to carry Earth's mass, volume, equatorial and polar radii,
! ellipticity, density, Bond albedo, black-body temperature, perihelion and
! aphelion as literals, printed under whatever `yplanet` said and one row above
! a correct mean radius. A plausible number from the wrong world is worse than
! an error, so the literals are gone: what remains is either a namelist value or
! is DERIVED from one.
!
! Mass, volume and density follow from `ga` and `plarad` alone, through
! `g = GM/a^2` on a sphere. Run on Earth's own ga and plarad they return 5.964,
! 108.34 and 5505 against the measured 5.972, 108.32 and 5514, which is the
! check that the derivation is the right one: the residual is the oblateness and
! the rotation this model does not have.
!
! Dropped rather than derived, because the model holds nothing they follow from:
! equatorial and polar radii and ellipticity (this planet is a sphere here), and
! Bond albedo, black-body temperature, perihelion and aphelion (the first is an
! outcome of the run and the last three need the star's luminosity, which
! reaches the model already collapsed into gsol0).

p_bignewton   = 6.67430E-11 ! Gravitational constant [m3/kg/s2], CODATA 2018
p_mass        = ga * plarad * plarad / p_bignewton / 1.0E24   ! [10^24 kg]
p_volume      = 4.0 * PI * plarad**3 / 3.0 / 1.0E19           ! [10^10 km3]
p_density     = p_mass * 1.0E24 / (p_volume * 1.0E19)         ! [kg/m3]
p_sidorbit    =  sidereal_year / sidereal_day ! Sidereal orbit period

write(nud,4000)
write(nud,1000)
write(nud,1100) 'Simulating:',yplanet
write(nud,1000)
write(nud,2000) 'Parameter','Units','Value'
write(nud,1000)
write(nud,3000) 'Mass'             ,'[10^24 kg]'  ,p_mass
write(nud,3000) 'Volume'           ,'[10^10 km3]' ,p_volume
write(nud,3000) 'Mean radius'      ,'[km]'        ,plarad/1000.0
write(nud,3000) 'Mean density'     ,'[kg/m3]'     ,p_density
write(nud,3000) 'Surface gravity'  ,'[m/s2]'      ,ga
write(nud,3000) 'Solar irradiance' ,'[W/m2]'      ,gsol0
write(nud,3000) 'Sidereal orbit period' ,'[days]' ,p_sidorbit
write(nud,3000) 'Sidereal rotation period','[h]'  ,sidereal_day/3600.0

if (nfixorb /= 0) then
   write(nud,3010) 'Using fixed orbit'       ,' '
   write(nud,3000) 'Longitude of perihelion' ,'[deg]' ,mvelp
   write(nud,3000) 'Equatorial inclination'  ,'[deg]' ,obliq
   write(nud,3000) 'Orbit eccentricity'      ,' '     ,eccen
else
   write(nud,3010) 'Using Berger orbit' ,'nfixorb=0'
endif

write(nud,3000) 'Rotation factor'       ,' '      ,rotspd
write(nud,3000) 'Gas constant'          ,' '      ,gascon
write(nud,1000)
write(nud,4000)

return

 1000 format(50('*'))
 1100 format('* ',a24,1x,a21,' *')
 2000 format('* ',a24,1x,a11,a10,' *')
 3000 format('* ',a24,1x,a11,f10.4,' *')
 3010 format('* ',a24,1x,a11,10x  ,' *')
 4000 format(/)
      end  


!          ===========
!          PLANET_STEP
!          ===========

subroutine planet_step
return
end
