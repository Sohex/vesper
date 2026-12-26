"""
Read raw exoplasim output files and postprocess them into netCDF output files.
"""
import numpy as np
import struct
import exoplasim.gcmt
import exoplasim.gcmt as gcmt
import exoplasim.filesupport
from exoplasim.filesupport import SUPPORTED
import scipy, scipy.integrate, scipy.interpolate
import os, sys
# Modified by the Vesper project, 2026-08-19 to 2026-09-07; see git history. GPL-2.0-or-later.
'''
This module is intended to be a near-replacement for the C++ burn7 utility, which in its present
form relies on deprecated and unsupported versions of the netcdf C and C++ libraries. This utility
relies instead on the netCDF4-python package, whose usage pattern is unlikely to become deprecated
at any point in the near future. Some features of burn7 are not included; notably at present only
netCDF output is supported, rather than the additional SRV and GRaDs formats supported by burn7.
Additionally, at least at first, there are the following restrictions:

    **Vertical levels will only be output in native sigma levels,** and will not be interpolated onto
    a pressure grid. This is unlikely to be supported in the future either, as the conversion of sigma
    to pressure is trivial, and interpolating onto a different pressure grid at the postprocessing step
    risks misleading end users and is liable to run into problems with non-Earthlike surface pressures.
    
    **Horizontal grid will only be Gaussian-spaced latitude-longitude,** rather than being optionally
    spherical harmonics, fourier coefficients, or zonal averages. The additional horizontal options present
    in burn7 will be supported in pyburn in future versions.
    
    **The Mars shortcut for derived variables is unsupported.** This will be supported in future versions.
'''

def _fftmodule(nlon):
    """The FFT extension that can transform `nlon` longitudes.

    THE CRITERION IS THE LONGITUDE COUNT. `pyfft` is the radix 8-4-3-2
    transform: it does one pass of radix 8, then radix 4 until fewer than four
    remain, then a single radix 3 or radix 2 tail, so it transforms
    `8 * 4**k * r` with `r` in 1, 2, 3 and nothing else. `pyfft991` is the
    FFT991 package, which factorises with 8, 6, 5, 4, 3 and 2 and covers the
    lengths `pyfft` cannot. That is the whole of the rule, and it is derived
    here from the radix loop rather than listed, so a longitude count nobody
    has thought about yet still routes correctly.

    WHAT THIS REPLACED. Six sites tested `nlat in [192,320]`, where `nlat` was
    `min(header[4],header[5])` -- the LATITUDE count -- against the LONGITUDE
    counts of T63 and T106. Both rungs therefore selected `pyfft`, whose table
    contains neither 192 nor 320, and its refusal is a bare Fortran `stop`:
    from inside an f2py extension that terminates the interpreter with status
    0, so the driver sees a successful process that wrote no output file.

    The project side of this rule is `lib/rungs.py:fft_module`, which routes
    the MODEL build to `fftmod` or `fft991mod` by the same derivation. This
    package has to stay importable on its own, so the rule is stated in both
    places rather than shared; each names the other.
    """
    n = int(nlon)
    if n % 8 == 0:
        r = n // 8
        while r % 4 == 0:
            r //= 4
        if r in (1, 2, 3):
            if sys.version[0] == "2":
                import exoplasim.pyfft2 as pyfft
            else:
                import exoplasim.pyfft as pyfft
            return pyfft
    if sys.version[0] == "2":
        import exoplasim.pyfft991v2 as pyfft
    else:
        import exoplasim.pyfft991 as pyfft
    return pyfft


def _log(destination,string):
    if destination is None:
        if string=="\n":
            print()
        else:
            print(string)
    else:
        with open(destination,"a") as f:
            f.write(string+"\n")


def _logcollected(logfile,rdataset,meta,key):
    '''Report the variable a loop iteration actually stored, read back out of `rdataset`.

    THIS READS THE STORE RATHER THAN A LOOP LOCAL, and that is the whole point.
    The line this replaces was

        _log(logfile,"Collected variable: ..."%(meta[0],variable.shape[0]))

    sitting after the derived-variable if/elif chain in `dataset` and in
    `advancedDataset`. `variable` is bound only by the arm that finds a code
    ALREADY IN THE RAW and by the derived arms that go through `_transformvar`
    under that name. The arms for `ua` (131), `va` (132), `spd` (259) and `wa`
    (137) each build and store their own array without ever binding it, and a
    code with no derivation arm at all stores nothing, so that line had two
    failure modes and no correct one:

    - a request whose FIRST key is one of those four, or is a code pyburn
      cannot derive, raised UnboundLocalError before anything was written.
      `HIGH_CADENCE_CODES = [131, 132, 259]` is exactly that shape, and it is
      why orbit 127 of run_67323a923013 fell into `integritycheck`'s
      example.nl fallback and left a twelve-bin average under the
      high-cadence name.
    - a later key of either shape found the name still bound from an earlier
      iteration and logged the shape of a DIFFERENT variable under the current
      one's name. Requesting ["139","145"] logged `bld` at 40 timestamps when
      the only thing in the dataset was `ts`, and a run's own `example.nl` asks
      for `vegnpp` on a configuration that writes no vegetation records.

    Initialising `variable` to None ahead of the loop would have stopped the
    crash and kept the second failure, which is worse than the bug: the log
    exists to say what was collected, and a log that names a variable the
    dataset does not contain is not a smaller defect than a traceback.
    `rdataset[meta[0]]` is what the iteration stored, so it cannot go stale,
    and its absence is the honest signal that the iteration produced nothing.

    A MISSING ENTRY IS REPORTED AND NOT RAISED, because on this path it is
    ordinary. The namelist a run postprocesses under lists every code the
    model was compiled to be able to write, not the codes this configuration
    actually wrote, so "requested, absent, underivable" is the normal state of
    a dozen entries in every `.nl` in the tree. Refusing there would fail every
    postprocessing pass this project makes. The contract that a specific
    request came back complete belongs to the caller that made it, which knows
    what it asked for and why; what belongs here is a log that never attributes
    one variable's shape to another's name.
    '''
    try:
        stored = rdataset[meta[0]][0]
    except KeyError:
        _log(logfile,"NOT COLLECTED:      %8s\t.... code %s is absent from the raw output and has no derivation"%(meta[0],key))
        return
    _log(logfile,"Collected variable: %8s\t.... %3d timestamps"%(meta[0],stored.shape[0]))


def _resolvekey(key):
    '''Turn one requested variable into (integer code as a string, metadata).

    THE ONE PLACE A REQUEST BECOMES A CODE. `dataset` and `advancedDataset`
    both promise three spellings of the same request -- the burn7 integer code,
    that code as a string, and the short variable name such as `ts` -- and both
    used to resolve them in a branch keyed on `type(key)==int`. Only the string
    branch normalised what it was given. An integer request therefore reached
    the derivation dispatch STILL AN INTEGER, compared unequal to every
    `key==str(...code)` arm it was written for, fell past all of them, and
    stored nothing: `dataset(raw,[131,132,259])` returned an empty dataset
    where `dataset(raw,["131","132","259"])` returned `ua`, `va` and `spd`.
    world-hs5z.

    Returning one canonical form makes the three spellings ONE code path
    instead of three that have to be kept in step, which is the thing that
    failed. `str()` rather than `int()` because every arm below, every
    `rawdata` key and every `ilibrary` key is already a string code.

    A NAME IS LOOKED UP IN `ilibrary` WHEN `slibrary` DOES NOT CARRY IT.
    `slibrary` is built from `ilibrary` once at import, and `ilibrary` is
    consulted at call time and is added to at run time -- that is how
    `exoplasim/scripts/run_exoplasim.py:register_energy_diagnostic_codes`
    makes codes 360-387 and 460-487 requestable without touching this file. So
    a row added after import is addressable by its code and, without the scan
    below, not by its name. Two spellings of one request that disagree is the
    defect this function exists to remove, so the scan closes it rather than
    leaving it for the one caller that happens to use a name. It runs only when
    the fast lookups have already missed.

    Raises the same `Exception` on an unknown request that both loops raised
    before, and with the same message, because a request naming a variable
    pyburn has no entry for is a caller error and not a property of the raw.
    '''
    code = str(key)
    if code in ilibrary:
        return code,ilibrary[code][:]
    if code in slibrary:
        entry = slibrary[code]
        #meta[0] is the NAME the caller asked by, which is what the store is
        #keyed on; slibrary holds the integer code there instead.
        return str(entry[0]),[code,entry[1],entry[2]]
    for icode in ilibrary:
        if ilibrary[icode][0]==code:
            return icode,ilibrary[icode][:]
    raise Exception("Unknown variable code requested: %s"%code)


#dictionary that can be searched by string (integer) codes
#
# EIGHT ROWS HERE ARE THIS FORK'S AND NOT UPSTREAM'S: 101 to 107 and 229. Each
# is a code `outmod.f90` WRITES and this table had no name for, so the record
# sat in every raw and `dataset` answered "Unknown variable code requested" --
# a diagnostic nobody could read back. world-k5db.
#
# NEITHER SET IS AN INVENTED NAME. 229 is `dwmax`, the model's own name for it
# (`plasimmod.f90:851`, "field capacity (m)"), and this project already calls
# it that at three sites: `restart_surface.py`'s `SurfaceRestartField(229,
# "dwmax")`, `restart_schema.py`'s policy row, and `build_surface_soil_water.py`
# in the component README. It is a STAGED surface field that coupled vegetation
# then owns under NVEG=2, so reading it back is how a staged value is compared
# against what the model has. 101 to 107 are the cloud forcing diagnostic
# (`radmod.f90:1799-1834`), which is the second radiation call made with the
# cloud cover zeroed: each term is the CLEAR-SKY twin of a row that is already
# here, so each takes that row's name with CF's `cs` suffix, that row's long
# name, and that row's units.
#
#     101 = dswfl(:,NLEP)  clear-sky 176 rss     104 = dlwfl(:,1)     179 rlut
#     102 = dlwfl(:,NLEP)  clear-sky 177 rls     105 = dfu(:,1)       203 rsut
#     103 = dswfl(:,1)     clear-sky 178 rst     106 = dfu(:,NLEP)    204 ssru
#                                                107 = dftu(:,NLEP)   205 stru
#
# THE ROWS ARE HERE RATHER THAN INSERTED BY A CALLER. `run_exoplasim.py`'s
# `register_energy_diagnostic_codes` puts codes 360-387 and 460-487 in at call
# time and argues that this keeps the vendored tree untouched because a `.venv`
# reinstall would drop a patch. That argument does not hold for this fork:
# ExoPlaSim is installed EDITABLE from `vendor/exoplasim`, so this file IS the
# installed one, and the fork is hard as of 2026-08-21 so there is no upstream
# merge to carry the divergence through. A run-time insertion is also
# CONDITIONAL and lives on the run path, so a scratch script calling
# `pyburn.dataset` directly would still not be able to name the field. 229 is
# written unconditionally by all three record writers, exactly as 267, 268 and
# 269 are, and those are rows here.
ilibrary = { "50":["nu"   ,"true_anomaly"                    ,"deg"        ],
             "51":["lambda","ecliptic_longitude"             ,"deg"        ],
             "52":["zdec" ,"solar_declination"               ,"deg"        ],
             "53":["rdist","orbital_distance"                ,"1"          ],
             "54":["rasc" ,"solar right ascension"           ,"deg"        ],
           "101":["rsscs","surface_net_shortwave_flux_clear_sky","W m-2"   ],
           "102":["rlscs","surface_net_longwave_flux_clear_sky","W m-2"    ],
           "103":["rstcs","toa_net_shortwave_flux_clear_sky" ,"W m-2"      ],
           "104":["rlutcs","toa_net_longwave_flux_clear_sky" ,"W m-2"      ],
           "105":["rsutcs","toa_outgoing_shortwave_flux_clear_sky","W m-2" ],
           "106":["ssrucs","surface_solar_radiation_upward_clear_sky","W m-2"],
           "107":["strucs","surface_thermal_radiation_upward_clear_sky","W m-2"],
            "110":["mld"  ,"mixed_layer_depth"               ,"m"          ], 
            "129":["sg"   ,"surface_geopotential"            ,"m2 s-2"     ],
            "130":["ta"   ,"air_temperature"                 ,"K"          ],
            "131":["ua"   ,"eastward_wind"                   ,"m s-1"      ],
            "132":["va"   ,"northward_wind"                  ,"m s-1"      ],
            "133":["hus"  ,"specific_humidity"               ,"1"          ],
            "134":["ps"   ,"surface_air_pressure"            ,"hPa"        ],
            "135":["wap"  ,"vertical_air_velocity"           ,"Pa s-1"     ],
            "137":["wa"   ,"upward_wind"                     ,"m s-1"      ],
            "138":["zeta" ,"atm_relative_vorticity"          ,"s-1"        ],
            "139":["ts"   ,"surface_temperature"             ,"K"          ],
            "140":["mrso" ,"lwe_of_soil_moisture_content"    ,"m"          ],
            "141":["snd"  ,"surface_snow_thickness"          ,"m"          ],
            "142":["prl"  ,"lwe_of_large_scale_precipitation","m s-1"      ],
            "143":["prc"  ,"convective_precipitation_rate"   ,"m s-1"      ],
            "144":["prsn" ,"lwe_of_snowfall_amount"          ,"m s-1"      ],
            "145":["bld"  ,"dissipation_in_atmosphere_bl"    ,"W m-2"      ],
            "146":["hfss" ,"surface_sensible_heat_flux"      ,"W m-2"      ],
            "147":["hfls" ,"surface_latent_heat_flux"        ,"W m-2"      ],
            "148":["stf"  ,"streamfunction"                  ,"m2 s-2"     ],
            "149":["psi"  ,"velocity_potential"              ,"m2 s-2"     ],
            "151":["psl"  ,"air_pressure_at_sea_level"       ,"hPa"        ],
            "152":["pl"   ,"log_surface_pressure"            ,"1"          ],
            "155":["d"    ,"divergence_of_wind"              ,"s-1"        ],
            "156":["zg"   ,"geopotential_height"             ,"m"          ],
            "157":["hur"  ,"relative_humidity"               ,"%"          ],
            "158":["tps"  ,"tendency_of_surface_air_pressure","Pa s-1"     ],
            "159":["u3"   ,"ustar"                           ,"m3 s-3"     ],
            "160":["mrro" ,"surface_runoff"                  ,"m s-1"      ],
            "161":["clw"  ,"liquid_water_content"            ,"1"          ],
            "162":["cl"   ,"cloud_area_fraction_in_layer"    ,"1"          ],
            "163":["tcc"  ,"total_cloud_cover"               ,"1"          ],
            "164":["clt"  ,"cloud_area_fraction"             ,"1"          ],
            "165":["uas"  ,"eastward_wind_10m"               ,"m s-1"      ],
            "166":["vas"  ,"northward_wind_10m"              ,"m s-1"      ],
            "167":["tas"  ,"air_temperature_2m"              ,"K"          ],
            "168":["td2m" ,"dew_point_temperature_2m"        ,"K"          ],
            "169":["tsa"  ,"surface_temperature_accumulated" ,"K"          ],
            "170":["tsod" ,"deep_soil_temperature"           ,"K"          ],
            "171":["dsw"  ,"deep_soil_wetness"               ,"1"          ],
            "172":["lsm"  ,"land_binary_mask"                ,"1"          ],
            "173":["z0"   ,"surface_roughness_length"        ,"m"          ],
            "174":["alb1" ,"surface_albedo_SW1"              ,"1"          ],
            "175":["alb"  ,"surface_albedo"                  ,"1"          ],
            "176":["rss"  ,"surface_net_shortwave_flux"      ,"W m-2"      ],
            "177":["rls"  ,"surface_net_longwave_flux"       ,"W m-2"      ],
            "178":["rst"  ,"toa_net_shortwave_flux"          ,"W m-2"      ],
            "179":["rlut" ,"toa_net_longwave_flux"           ,"W m-2"      ],
            "180":["tauu" ,"surface_eastward_stress"         ,"Pa"         ],
            "181":["tauv" ,"surface_northward_stress"        ,"Pa"         ],
            "182":["evap" ,"lwe_of_water_evaporation"        ,"m s-1"      ],
            "183":["tso"  ,"climate_deep_soil_temperature"   ,"K"          ],
            "184":["alb2" ,"surface_albedo_SW2"              ,"1"          ],
            "185":["rsds1","surface_downwelling_shortwave_SW1","W m-2"      ],
            "186":["rsds2","surface_downwelling_shortwave_SW2","W m-2"      ],
            "201":["tasmax","air_temperature_2m_maximum"     ,"K"          ],
            "202":["tasmin","air_temperature_2m_minimum"     ,"K"          ],
            "203":["rsut" ,"toa_outgoing_shortwave_flux"     ,"W m-2"      ],
            "204":["ssru" ,"surface_solar_radiation_upward"  ,"W m-2"      ],
            "205":["stru" ,"surface_thermal_radiation_upward","W m-2"      ],
            "207":["tso2" ,"soil_temperature_level_2"        ,"K"          ],
            "208":["tso3" ,"soil_temperature_level_3"        ,"K"          ],
            "209":["tso4" ,"soil_temperature_level_4"        ,"K"          ],
            "210":["sic"  ,"sea_ice_cover"                   ,"1"          ],
            "211":["sit"  ,"sea_ice_thickness"               ,"m"          ],
            "218":["snm"  ,"snow_melt"                       ,"m s-1"      ],
            "221":["sndc" ,"snow_depth_change"               ,"m s-1"      ],
            "229":["dwmax","field_capacity"                  ,"m"          ],
            "230":["prw"  ,"atmosphere_water_vapor_content"  ,"kg m-2"     ],
            "231":["mrrob","subsurface_runoff"                ,"m s-1"      ],
            "232":["glac" ,"glacier_cover"                   ,"1"          ],
            "238":["tsn"  ,"snow_temperature"                ,"K"          ],
            "259":["spd"  ,"wind_speed"                      ,"m s-1"      ],
            "260":["pr"   ,"total_precipitation"             ,"m s-1"      ],
            "261":["ntr"  ,"net_top_radiation"               ,"W m-2"      ],
            "262":["nbr"  ,"net_bottom_radiation"            ,"W m-2"      ],
            "263":["hfns" ,"surface_downward_heat_flux"      ,"W m-2"      ],
            "264":["wfn"  ,"net_water_flux"                  ,"m s-1"      ],
            "265":["dqo3" ,"ozone_concentration"             ,"unknown"    ],
            "266":["lwth" ,"local_weathering"                ,"W_earth"    ],
            "267":["grnz" ,"ground_geopotential"             ,"m2 s-2"     ],
            "268":["icez" ,"glacier_geopotential"            ,"m2 s-2"     ],
            "269":["netz" ,"net_geopotential"                ,"m2 s-2"     ],
            "273":["dpdx" ,"d(ps)/dx"                        ,"Pa m-1"     ],
            "274":["dpdy" ,"d(ps)/dy"                        ,"Pa m-1"     ],
            "277":["hlpr" ,"half_level_pressure"             ,"Pa"         ],
            "278":["flpr" ,"full_level_pressure"             ,"Pa"         ],
            "279":["thetah","half_level_potential_temperature","K"         ],
            "280":["theta","full_level_potential_temperature","K"          ],
            "298":["vegf"     ,"forest_cover"                        ,"1"           ],
            "299":["veglai"   ,"vegetation_leaf_area_index"          ,"nondimen"    ],
            "300":["veggpp"   ,"vegetation_gross_primary_production" ,"kg C m-2 s-1"],
            "301":["vegnpp"   ,"vegetation_net_primary_production"   ,"kg C m-2 s-1"],
            "302":["vegppl"   ,"vegetation_light-lim_GPP"            ,"kg C m-2 s-1"],
            "303":["vegppw"   ,"vegetation_h2o-lim_GPP"              ,"kg C m-2 s-1"],
            "304":["vegplantc","vegetation_plant_carbon"             ,"kg C m-2"    ],
            "305":["vegsoilc" ,"vegetation_soil_carbon"              ,"kg C m-2"    ],
            "306":["vegnogrow","vegetation_no_growth_allocation"     ,"kg C m-2 s-1"],
            "307":["veghresp" ,"vegetation_heterotrophic_respiration","kg C m-2 s-1"],
            "308":["veglitter","vegetation_litter_production"        ,"kg C m-2 s-1"],
            "318":["czen" ,"cosine_solar_zenith_angle"       ,"nondimen"   ],
            "319":["wthpr","weatherable_precipitation"       ,"mm day-1"   ],
            "320":["mint" ,"minimum_temperature"             ,"K"          ],
            "321":["maxt" ,"maximum_temperature"             ,"K"          ],
            "322":["cape" ,"convective_available_potential_energy","J kg-1"],
            "323":["lnb"  ,"level_neutral_buoyancy"          ,"hPa"        ],
            "324":["sdef" ,"troposphere_entropy_deficit"     ,"1"          ],
            "325":["absz" ,"sigma=0.85_abs_vorticity"        ,"s-1"        ],
            "326":["umax" ,"maximum_potential_intensity"     ,"m s-1"      ],
            "327":["vent" ,"ventilation_index"               ,"1"          ],
            "328":["vrumax","ventilation_reduced_maximum_wind","m s-1"     ],
            "329":["gpi"  ,"genesis_potential_index"            ,"1"       ],
            "404":["dfu"  ,"shortwave_up"                    ,"W m-2"      ],
            "405":["dfd"  ,"shortwave_down"                  ,"W m-2"      ],
            "406":["dftu"  ,"longwave_up"                    ,"W m-2"      ],
            "407":["dftd"  ,"longwave_down"                  ,"W m-2"      ],
            "408":["dtdt"  ,"rad_heating_rate"               ,"K s-1"      ],
            "409":["dfdz"  ,"flux_convergence"               ,"W m-3"      ],
            "410":["mmr"   ,"aerosol_mass_mixing_ratio"      ,"kg kg-1"    ],
            "411":["nrho"  ,"aerosol_number_density"         ,"particles m-3"]}

#dictionary that can be searched by string codes
slibrary = {}
for key in ilibrary:
    kcode = int(key)
    name = ilibrary[key][0]
    longn = ilibrary[key][1]
    units = ilibrary[key][2]
    slibrary[name] = [kcode,longn,units]


# THE MODEL'S OWN SATURATION, BOTH BRANCHES. WORLD-HF12.
#
# `plasimmod.f90` carries two Magnus-Teten triples and reaches them through the
# elemental functions `ra1s`, `ra2s` and `ra4s`, each of which returns the ice
# coefficient below `tmelt` and the liquid one at or above it. `rainmod.f90`
# calls those functions at 34 sites, so every saturation the model integrates is
# on the branch the local temperature selects. Postprocessing relative humidity
# from the liquid triple alone therefore disagrees with the model wherever the
# air is below freezing, which on this world is a large fraction of the land in
# winter: saturation over ice is about 25 per cent below the liquid value at
# 250 K, so a liquid-only `hur` reads correspondingly LOW there.
#
# The values are `p_earth.f90`'s and are the ones the model compiles in. They
# are not namelist keys, so they cannot drift between a run and its
# postprocessing without a rebuild.
_RV      = 461.51
_TMELT   = 273.16        # plasimmod.f90's tmelt
_RA1     = 610.78        # p_earth.f90, over liquid water
_RA2     =  17.2693882
_RA4     =  35.86
_RA1I    = 610.66        # p_earth.f90, over ice
_RA2I    =  21.875
_RA4I    =   7.65


# WHAT A FIELD IS, where its name and units cannot say it. Written onto the
# variable as a `comment` attribute, because a consumer reading a product it did
# not generate has the attributes and nothing else. Each entry names the defect
# it exists to stop someone walking into.
FIELD_NOTES = {
    "hur": ("Relative humidity in PERCENT. Formed from the interval-mean "
            "temperature and the interval-mean specific humidity, which is a "
            "nonlinear function of both, so this is NOT the interval mean of "
            "relative humidity. Saturation follows the model's own branch: "
            "over ice below 273.16 K and over liquid water at or above it. "
            "Specific humidity `hus` is the linear quantity the model "
            "integrates and is what a consumer that needs a mean should use."),
    "tasmax": ("Maximum over the output window of `tas`, the near-surface AIR "
               "temperature. Extremal, not a mean: `outreset` clears it at "
               "every regular write. This is the pair `maxt`/`mint` is NOT: "
               "those are extrema of the surface temperature `ts`."),
    "tasmin": ("Minimum over the output window of `tas`, the near-surface AIR "
               "temperature. Extremal, not a mean. See `tasmax`."),
    "maxt": ("Maximum over the output window of `ts`, the SURFACE "
             "temperature, not of the near-surface air temperature. It "
             "brackets `ts` and need not bracket `tas`. The air-temperature "
             "extrema are `tasmax` and `tasmin`."),
    "mint": ("Minimum over the output window of `ts`, the SURFACE "
             "temperature. See `maxt`."),
    "spd": ("The speed of the INTERVAL-MEAN WIND VECTOR at each model level, "
            "sqrt(ua^2 + va^2), and not the mean wind speed. In the low-I/O "
            "regime `ua` and `va` are already interval means, so this is "
            "|mean vector|, which is at or below the mean speed whenever the "
            "wind turns within an interval and cannot be corrected after the "
            "fact. It also carries a level axis rather than a near-surface "
            "value. A consumer that needs the mean SPEED takes it from the "
            "ecological stream, whose `ecowind` (code 614) accumulates "
            "sqrt(u^2 + v^2) at the lowest model level every timestep."),
}


def saturation_specific_humidity(temp,pa,gascon):
    """Saturation specific humidity on the model's own branch, per gridpoint.

    `temp` in K, `pa` the pressure at the same points in Pa, `gascon` the dry
    gas constant the run was integrated with. Returns kg/kg.

    The exponent is clamped to the same +/-80 the model clamps it to at every
    one of its own saturation sites, so the two agree in the tails as well as
    in the branch. Without the clamp the liquid formula's pole at `temp = ra4`
    is a divide that overflows rather than a value the model would have used.
    """
    ra1 = np.where(temp < _TMELT,_RA1I,_RA1)
    ra2 = np.where(temp < _TMELT,_RA2I,_RA2)
    ra4 = np.where(temp < _TMELT,_RA4I,_RA4)
    rdbrv = gascon / _RV
    zarg = np.clip(ra2 * (temp-_TMELT)/(temp-ra4),-80.0,80.0)
    #The saturation vapour pressure over the local pressure gives a saturation
    #mixing ratio; the second line converts that to a specific humidity.
    zqsat = rdbrv * ra1 * np.exp(zarg) / pa
    zqsat *= 1.0 / (1.0 - (1.0/rdbrv-1.0)*zqsat)
    return zqsat


# FIVE CODES OF burn7's ARE DELIBERATELY ABSENT HERE: 268, 269, 270, 271 and
# 275. They each had a derivation arm below and none of the five was
# requestable, so the arms had never run. world-e9yz.
#
# 268 AND 269 ARE THIS MODEL'S, NOT burn7's. `outmod.f90` writes glacier
# elevation as 268 and ground-plus-glacier elevation as 269 on every stream it
# writes, unconditionally, and `ilibrary` names them `icez` and `netz` to match
# what the model puts in the raw. burn7 numbers shortwave and longwave net
# atmospheric radiation there. The raw is the authority for what a code MEANS
# in it, so the arms lost: on any stream this model writes, the already-present
# branch takes 268 and 269 before the dispatch is reached, and on a raw missing
# them the arms would have stored a radiative flux under the name `icez` and
# the units `m2 s-2`. A dead arm and a mislabelled one, from one collision.
#
# 270, 271 AND 275 WERE NEVER `ilibrary` KEYS, so the head of the per-key loop
# raised "Unknown variable code requested" before their arms could be reached,
# and each arm opened with `ilibrary[key]` and would have raised again if it
# had been. They were not repaired by adding three rows because each is an
# exact arithmetic combination of codes that ARE addressable, so nothing is
# lost and no new name had to be invented:
#
#     270 net atmospheric radiation      = 261 - 262
#     275 precipitation plus evaporation = 260 + 182
#     271 water added to the bucket      = 260 + 182 - 221
#
# 271 is the clearest case: its own arm carried the comment that actual runoff
# is precipitation plus evaporation plus melt plus soil water minus the bucket
# maximum, which is not what it computed, and code 160 carries the model's own
# surface runoff.

geopotcode  = 129 #done
tempcode    = 130 #done
ucode       = 131 #done
vcode       = 132 #done
humcode     = 133 #done
pscode      = 134 #done
wcode       = 135 #done
wzcode      = 137 #done
vortcode    = 138 #done
tscode      = 139 #done
stfcode     = 148 #done
vpotcode    = 149 #done
slpcode     = 151 #done
lnpscode    = 152 #done
divcode     = 155 #done
geopotzcode = 156 #done
rhumcode    = 157 #done
spdcode     = 259 #done
preccode    = 260 #done
ntopcode    = 261 #done
nbotcode    = 262 #done
nheatcode   = 263 #done
nh2ocode    = 264 #done
dpsdxcode   = 273 #done
dpsdycode   = 274 #done
hpresscode  = 277 #done
fpresscode  = 278 #done
thetahcode  = 279 #done
thetafcode  = 280 #done


# WHICH RAW RECORDS EACH DERIVATION READS, so that a request for a code this
# raw cannot support is REPORTED rather than raised.
#
# Every arm below indexes `rawdata` directly. A code the raw does not carry
# therefore came back as a bare `KeyError('142')` -- naming neither the
# variable requested nor the reason -- and it came back from the middle of a
# per-key loop, so it took the whole conversion with it and no earlier
# variable was written either. `dataset(raw,["260"])` on a stream with no
# precipitation records is the whole reproduction.
#
# That is the same disposition question `_logcollected` settles for a code with
# no derivation at all, and it gets the same answer for the same reason: the
# namelist a run postprocesses under lists every code the model was COMPILED to
# be able to write, not the codes this configuration wrote, and the default
# request when no namelist is given is every key in `ilibrary`. Under either,
# "requested, derivable in principle, unsupported by this raw" is ordinary. So
# the loop logs what is missing, skips the arm and goes on, and the contract
# that a particular request came back complete stays with the caller that made
# it.
#
# DECLARED HERE RATHER THAN CAUGHT AROUND THE DISPATCH so that the requirement
# is inspectable and can be checked against the arms themselves;
# `exoplasim/scripts/verify_high_cadence_rescue.py` reads the `rawdata[...]`
# sites out of both dispatch chains and fails if this table and the code
# disagree in either direction. A blanket `except KeyError` would also have
# swallowed a genuine indexing bug inside an arm.
#
# An entry may name a code that is itself derivable only if that code's own arm
# runs first, and none of these do: no code appearing on the right-hand side
# below has a derivation arm, so presence in the raw is the whole test.
_DERIVATION_INPUTS = {
    str(ucode)      : ("155","138"),
    str(vcode)      : ("155","138"),
    str(spdcode)    : ("155","138"),
    str(dpsdxcode)  : (),
    str(dpsdycode)  : (),
    str(preccode)   : ("142","143"),
    str(ntopcode)   : ("178","179"),
    str(nbotcode)   : ("176","177"),
    str(nheatcode)  : ("146","147","176","177","218"),
    str(nh2ocode)   : ("142","143","160","182"),
    str(wcode)      : ("155","138"),
    str(wzcode)     : ("130","155","138"),
    str(pscode)     : (),
    str(vpotcode)   : ("155",),
    str(stfcode)    : ("138","155"),
    str(slpcode)    : ("129","130"),
    str(geopotzcode): ("129","130","133"),
    str(rhumcode)   : ("130","133"),
    str(hpresscode) : (),
    str(fpresscode) : (),
    str(thetahcode) : ("130","139"),
    str(thetafcode) : ("130","139"),
}


def _missingderivationinputs(rawdata,key):
    '''The raw records `key`'s derivation needs and this raw does not have.

    Empty for a code with no arm: nothing is claimed about those here, and
    `_logcollected` reports them at the end of the iteration instead.
    '''
    return [code for code in _DERIVATION_INPUTS.get(key,())
            if code not in rawdata]


def _lognotderived(logfile,meta,key,missing):
    '''Say which record the derivation wanted, not just that something failed.'''
    _log(logfile,"NOT COLLECTED:      %8s\t.... code %s is derived from code%s %s, which this raw does not carry"
                 %(meta[0],key,"" if len(missing)==1 else "s",", ".join(missing)))


#Constants

MARS_GRAV   = 3.728
MARS_RADIUS = 3400000.0
MARS_RD     = 189.0
L_TIMES_RHOH2O = -333700000.0
# Earth's International Standard Atmosphere temperature lapse rate, K/m. A
# DEFAULT AND NOT AN ANSWER: it is used only to reduce surface pressure to sea
# level as psl (code 151), and that reduction is only as good as the rate it
# extrapolates with. This project measures its own rate in lib/lapse.py and
# leaves 151 out of the codes it writes; see world-ld1.
RLAPSE_EARTH = 0.0065
# ECMWF's cold-surface guard for the same reduction, K. Calibrated on Earth's
# surface temperature distribution: it fires wherever the bottom-level
# temperature is below it and warms tstar by half the shortfall. On a world
# whose land sits below 255 K for more of its orbit than Earth's does, it fires
# over ordinary terrain rather than the exceptional case it was written for.
PSL_COLD_GUARD_K_EARTH = 255.0
RH2O        = 1000 * 1.380658e-23*6.0221367e+23 / 18.0153


def _getEndian(fbuffer):
    '''Determine Endian-ness of the buffer'''
    import sys
    byteorder = sys.byteorder
    if byteorder=="little":
        endian="<"
    else:
        endian=">"
    tag = struct.unpack('i',fbuffer[:4])[0]
    if tag>1024:   #If we get a huge number for what should be an 8-word header, flip the byte order
        if endian==">": #We're in a Big-Endian system, and the buffer was written in little-Endian.
            endian="<"
        else: #We're in a little-Endian system, and the buffer was written in Big-Endian.
            endian=">"
    elif tag==0: #it was an 8-byte record marker
        tag = struct.unpack('l',fbuffer[:8])[0]
        if tag>1024:   #If we get a huge number for what should be an 8-word header, flip the byte order
            if endian==">": #We're in a Big-Endian system, and the buffer was written in little-Endian.
                endian="<"
            else: #We're in a little-Endian system, and the buffer was written in Big-Endian.
                endian=">"
    return endian
def _getwordlength(fbuffer,n,en,fmt='i'):
    '''Determine if we're dealing with 32-bit output or 64-bit.
    
    At the moment, all exoplasim outputs are 32-bit, even if run in 64-bit. However, we should build
    compatibility for this eventuality in the future.
    
    Parameters
    ----------
    fbuffer : bytes
        Binary bytes read from a file opened with ``mode='rb'`` and read with ``file.read()``. 
    n : int
        The index of the byte at which to check. This should be the start of the first word of the 
        variable in question.
    en : str
        Endianness, denoted by ">" or "<"
    fmt : str
        Expected type of the word--'i' for integers (longs), and 'd' for floats (doubles). 
    
    Returns
    -------
    int, str
       Word length in bytes, and format string for a word--4 for 32 bit, and 8 for 64 bit. 'i' for a 
       4-byte int, 'l' for an 8-byte int, 'f' for a 4-byte float, and 'd' for an 8-byte float.
    '''

    tag = struct.unpack(en+fmt,fbuffer[n:n+4])[0]
    wordlength=4
    if tag==0:
        wordlength=8
    if fmt=='i' and wordlength==8:
        fmt='l'
    elif fmt=='f' and wordlength==8:
        fmt='d'
    return wordlength,fmt
def readrecord(fbuffer,n,en,ml,mf):
    '''Read a Fortran record from the buffer, starting at index n, and return the header, data, and updated n.
    
    Parameters
    ----------
    fbuffer : bytes
        Binary bytes read from a file opened with ``mode='rb'`` and read with ``file.read()``. 
    n : int
        The index of the word at which to start, in bytes. A 32-bit word has length 4, so the current 
        position in words would be 4*n assuming 4-byte words, or 8*n if 64 bits and 8-byte words.
    en : str
        Endianness, denoted by ">" or "<"
    ml : int
        Length of a record marker
    mf : str
        Format of the record marker ('i' or 'l')
        
    Returns
    -------
    array-like, array-like, int
        A tuple containing first the header, then the data contained in the record, and finally the new
        position in the buffer in bytes.
    '''
    if n<len(fbuffer):
        header,view,n = _decoderecord(fbuffer,n,en,ml,mf)
        return header,view.astype(np.float64),n
    else:
        raise Exception("Reached end of buffer!!!")

def _decoderecord(fbuffer,n,en,ml,mf):
    '''Decode one Fortran record, returning its payload as a numpy VIEW on the buffer.

    This is :py:func:`readrecord <exoplasim.pyburn.readrecord>` without the bounds
    check and without the copy, so that a caller reading the whole file can defer
    the copy to one concatenation per variable.

    The payload is decoded with ``np.frombuffer`` rather than ``struct.unpack``.
    ``struct.unpack`` builds one Python float object per value -- 8192 of them for
    a T42 grid record, and there are of order 81,000 such records in an orbit --
    and that boxing was the whole of the read cost once the quadratic
    accumulation was gone. ``np.frombuffer`` touches no Python objects at all.
    Callers promote to float64, which is the dtype ``np.asarray`` produced from
    the old tuple of Python floats, so both values and dtype are unchanged.

    Word length is derived from the ratio of the
    record's length in bytes to its length in words, but without re-reading the
    header to do so.

    Parameters
    ----------
    fbuffer : bytes
        Binary bytes read from a file opened with ``mode='rb'`` and read with ``file.read()``.
    n : int
        The index of the byte at which to start.
    en : str
        Endianness, denoted by ">" or "<"
    ml : int
        Length of a record marker
    mf : str
        Format of the record marker ('i' or 'l')

    Returns
    -------
    tuple, numpy.ndarray, int
        The header, a read-only view of the record data in the file's own word
        length, and the new position in the buffer in bytes.
    '''
    markerfmt = en+mf
    headerbytes = struct.unpack_from(markerfmt,fbuffer,n)[0]
    n+=ml
    header = struct.unpack_from(en+(headerbytes//4)*'i',fbuffer,n)
    n+=headerbytes+ml #Add one word for restatement of header length (for backwards seeking)
    databytes = struct.unpack_from(markerfmt,fbuffer,n)[0]
    n+=ml
    wl = databytes//(header[4]*header[5]) #bytes per word: record bytes over record words
    view = np.frombuffer(fbuffer,dtype=np.dtype(en+('f4' if wl==4 else 'f8')),
                         count=databytes//wl,offset=n)
    n+=databytes+ml #additional marker for restatement of datalength
    return header,view,n

# THE BODY OF `readallvariables` USED TO BE REPEATED HERE, unreachable after
# the return above and complete with its docstring: residue of the restore
# argued below, where the function was pasted back without the stub body it
# replaced being removed. It never ran, and what it cost is that an edit to
# "the" accumulation loop had two candidates and only one of them live. The
# live one is `readallvariables` below.


def refactorvariable(variable,header,ntimes=None,nlev=10):
    '''Given a 1D data array extracted from a file with :py:func:`readrecord <exoplasim.pyburn.readrecord>`, reshape it into its appropriate dimensions.
    
    Parameters
    ----------
    variable : array-like
        Data array extracted from an output file using :py:func:`readrecord <exoplasim.pyburn.readrecord>`.
        Can also be the product of a concatenated file assembled with
        :py:func:`readvariable <exoplasim.pyburn.readvariable>`.
    header : array-like
        The header array extracted from the record associated with ``variable``. This header contains
        dimensional information.
    nlev : int, optional
        The number of vertical levels in the variable. If 1, vertical levels will not be a dimension in
        the output variable.
        
    Returns
    -------
    numpy.ndarray
        A numpy array with dimensions inferred from the header.
    '''
    dim1 = max(header[4],header[5])
    dim2 = min(header[4],header[5])
    if header[1]==1:
        nlevs=nlev
        if ntimes is not None:
            if ntimes*nlevs*dim1*dim2<len(variable):
                nlevs=int(len(variable)/(ntimes*dim1*dim2))
        else:
            if len(variable)%(float(len(variable))/(dim1*dim2*nlevs))!=0:
                nlevs+=1
    else:
        nlevs=1
        if ntimes is not None and ntimes*dim1*dim2>len(variable):
            ntimes = int(len(variable)//(dim1*dim2))
    if ntimes is None:
        ntimes = int(len(variable)//(dim1*dim2*nlevs))
    if nlevs==1:
        if dim2==1:
            if dim1==1:
                newvar = np.reshape(variable,(ntimes,))
            else:
                newvar = np.reshape(variable,(ntimes,dim1))
        else:
            newvar = np.reshape(variable,(ntimes,dim2,dim1))
    else:
        if dim2==1:
            if dim1==1:
                newvar = np.reshape(variable,(ntimes,nlevs))
            else:
                newvar = np.reshape(variable,(ntimes,nlevs,dim1))
        else:
            newvar = np.reshape(variable,(ntimes,nlevs,dim2,dim1))
            
    return newvar

# RESTORED. `readfile` below is the only caller and it is on the live
# postprocessing path -- `pyburn.postprocess` reaches it for every raw output
# file -- so removing this left every run raising `NameError: readallvariables`
# the moment it postprocessed its first orbit, having integrated fine.
#
# WHY THE SWEEP TOOK IT. `world-ro6` collected FORTRAN subroutine headers out of
# plasim/src and matched them against the Fortran call graph. That is sound for
# Fortran and blind on a Python file, so applying it here asked a question the
# instrument could not answer; its verdict names four other pyburn procedures
# and not this one, so it went out as collateral rather than as a finding. Four
# of the five really were dead, which is why the result looked right. Nothing
# caught it because no gate postprocesses a raw file.
#
# The joined-once accumulation below is the repair that took a T42 orbit's read
# from 304 s to 29 s and is kept verbatim: restoring this function as the
# deleting commit last saw it would have silently reverted it.
def readallvariables(fbuffer):
    '''Extract all variables and their headers from a file byte buffer.
    
    Doing this and then only keeping the codes you want may be faster than extracting variables one by one,
    because it only needs to seek through the file one time.
    
    Parameters
    ----------
    fbuffer : bytes
        Binary bytes read from a file opened with ``mode='rb'`` and read with ``file.read()``.
    
    Returns
    -------
    dict, dict
        A dictionary containing all variable headers (by variable code), and a dictionary containing all
        variables, again by variable code.
    '''
    
    en = _getEndian(fbuffer)
    ml,mf = _getwordlength(fbuffer,0,en)
    
    n=0
    mainheader,zsig,n = readrecord(fbuffer,n,en,ml,mf)
    
    headers= {'main':mainheader}
    variables = {'main':zsig}
    nlev=mainheader[6]
    variables["sigmah"] = zsig[:nlev]
    variables["time"] = []
    
    # Records are collected per code and joined ONCE. This replaced
    # `np.append(accumulated, field)` per record, which reallocates and copies
    # the whole accumulated array every call and makes reading QUADRATIC in
    # record count. On a T42 orbit of ~81k records it dominated postprocessing:
    # joining once took the same job from 304 s to 29 s. np.append flattens,
    # so a 1-D concatenate gives the identical result.
    _chunks = {}
    _widths = {}
    nbuffer = len(fbuffer)
    while n<nbuffer:
        header,field,n = _decoderecord(fbuffer,n,en,ml,mf)
        kcode = str(header[0])
        if header[0]==139:
            variables["time"].append(header[6]) #nstep-nstep1 (timesteps since start of run)
        if kcode not in _chunks:
            _chunks[kcode] = [field]
            _widths[kcode] = len(field)
            headers[kcode] = header
        else:
            #ONE CODE, ONE RECORD SHAPE, established here rather than assumed.
            #`headers[kcode]` keeps the FIRST record's dimensions and
            #`refactorvariable` reshapes the whole joined array by them, so
            #records of two lengths under one code do not fail -- they reshape
            #into a variable with the wrong time axis and the wrong values,
            #under whatever name the table supplies. Every writer in
            #`outmod.f90` satisfies this: a multi-level field is one record per
            #level and each is nlat*nlon or NSP, and a scalar is length 1.
            #
            #WHAT BREAKS IT is two DIFFERENT fields sharing a code in one
            #stream, and the model could produce that. `outdiag` numbers its
            #optional diagnostic arrays off the loop index, and off the bases
            #they carried the 2-D spectral block started at 51 -- into the same
            #unit 40 that `outsc` writes the orbital elements 51 to 54 into.
            #The record LENGTHS differ, NESP against 1, which is what makes the
            #collision detectable at all; the names never could be. Refusing
            #the read is the only honest answer, because the joined array is
            #not the variable the table names and nothing downstream can tell.
            #
            #The numbering was repaired in the model: `plasimmod.f90` bases the
            #four blocks at 700, 800, 900 and 1000 with 99 codes each, clear of
            #everything else this model writes, `check_diagnostic_blocks`
            #refuses a count that would run one block onto the next, and
            #`exoplasim/scripts/lint_diag_arrays.py` holds the bands disjoint
            #against the source. This stays as the far end of that question:
            #it fires on a raw read from any binary, including one built before
            #the renumber, and on any other way two fields reach one code.
            #world-k5db, world-2v9z.
            if len(field)!=_widths[kcode]:
                raise Exception(
                    "Code %s carries records of two lengths in this file, %d and %d. "
                    "One code is one variable and one record shape; two fields sharing "
                    "a code cannot be told apart once read, so this file cannot be "
                    "postprocessed. If an optional diagnostic block is enabled, its "
                    "codes are colliding with the ones pyburn.ilibrary names."
                    %(kcode,_widths[kcode],len(field)))
            _chunks[kcode].append(field)
    
    # The records are views on fbuffer in the file's own word length; the copy
    # and the promotion to float64 happen once per code, here, rather than once
    # per record.
    for _kcode,_parts in _chunks.items():
        variables[_kcode] = (_parts[0].astype(np.float64) if len(_parts)==1
                             else np.concatenate(_parts,dtype=np.float64))
    
    return headers, variables


def readfile(filename):
    '''Extract all variables from a raw plasim output file and refactor them into the right shapes
    
    This routine will only produce what it is in the file; it will not compute derived variables.
    
    Parameters
    ----------
    filename : str
        Path to the output file to read
        
    Returns
    -------
    dict
        Dictionary of model variables, indexed by numerical code
    '''
    
    with open(filename,"rb") as fb:
        fbuffer = fb.read()
    
    headers, variables = readallvariables(fbuffer)
    
    nlevs = len(variables['sigmah'])
    sigmah = variables['sigmah']
    
    kcodes = list(variables.keys())
    kcodes.remove('sigmah')
    
    time = variables["time"]
    ntimes = len(time)
    kcodes.remove("time")
    
    data = {}
    
    for key in kcodes:
        data[key] = refactorvariable(variables[key],headers[key],ntimes=ntimes,nlev=nlevs)
    
    nlat = min(headers['main'][4],headers['main'][5])
    nlon = max(headers['main'][4],headers['main'][5])
    ntru = headers['main'][7]
    
    pyfft = _fftmodule(nlon)
    
    
    sid,gwd = pyfft.inigau(nlat)
    rlat = np.arcsin(sid)
    lat = rlat*180.0/np.pi
    
    lon = np.arange(nlon)/float(nlon)*360.0
    rlon = lon*np.pi/180.0
    
    sigmab = np.append([0,],sigmah)
    sigma = 0.5*(sigmab[0:-1]+sigmab[1:]) #Mid-layer sigma
    
    data["lev"] = sigma[:]
    data["lat"] = lat[:]
    data["lon"] = lon[:]
    data["time"]= time[:]

    return data

def _transformvar(lon,lat,variable,meta,nlat,nlon,nlev,ntru,ntime,mode='grid',
                  substellarlon=180.0,physfilter=False,zonal=False,presync=False):
    '''Ensure a variable is in a given horizontal mode.
    
    Parameters
    ----------
    lon : array-like
        Longitude array, in degrees
    lat : array-like
        Latitude array, in degrees
    variable : array-like
        Data array from dataset
    meta : list
        Meta array from dataset
    nlat : int 
        Number of latitudes
    nlon : int 
        Number of longitudes
    nlev : int 
        Number of vertical levels
    ntru : int 
        Truncation wavenumber
    ntime : int 
        Number of output frames
    mode : str, optional
        Horizontal output mode. Can be 'grid', meaning the Gaussian latitude-longitude grid used
        in ExoPlaSim, 'spectral', meaning spherical harmonics, 
        'fourier', meaning Fourier coefficients and latitudes, 'synchronous', meaning a
        Gaussian latitude-longitude grid in the synchronous coordinate system defined in
        Paradise, et al (2021), with the north pole centered on the substellar point, or
        'syncfourier', meaning Fourier coefficients computed along the dipolar meridians in the
        synchronous coordinate system (e.g. the substellar-antistellar-polar meridian, which is 0 degrees,
        or the substellar-evening-antistellar-morning equatorial meridian, which is 90 degrees). Because this
        will get assigned to the original latitude array, that will become -90 degrees for the polar
        meridian, and 0 degrees for the equatorial meridian, identical to the typical equatorial coordinate
        system.
    substellarlon : float, optional
        If mode='synchronous', the longitude of the substellar point in equatorial coordinates,
        in degrees
    physfilter : bool, optional
        Whether or not a physics filter should be used when transforming spectral variables to
        Fourier or grid domains
    zonal : bool, optional
        For grid modes ("grid" and "synchronous"), compute and output zonal means
    presync : bool, optional
        If True, the data have already been rotated into a synchronous coordinate system
        
    Returns
    -------
    numpy.ndarray
        Transformed array
    '''
    
    pyfft = _fftmodule(nlon)
    
    if nlev in variable.shape:
        levd = "lev"
    elif nlev+1 in variable.shape:
        levd = "levp"
        
    if mode=="grid":
        if (ntru+1)*(ntru+2) in variable.shape: #spectral variable
            if len(variable.shape)==3: #Include lev
                nlevs = variable.shape[1]
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes*nlevs,variable.shape[2])))
                           )
                gridshape = (ntimes,nlevs,nlat,nlon)
                dims = ["time",levd,"lat","lon"]
            else:
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes,variable.shape[1])))
                           )
                gridshape = (ntimes,nlat,nlon)
                dims = ["time","lat","lon"]
            gridvar = pyfft.sp2gp(spvar,nlat,nlon,ntru,int(physfilter))
            gridvar = np.reshape(np.transpose(gridvar),gridshape)
            gridvar = np.roll(gridvar,nlon//2,axis=-1)
        else: #grid variable
            gridvar = variable
            if len(variable.shape)==3:
                dims = ["time","lat","lon"]
            elif len(variable.shape)==2: #column
                dims = ["time",levd]
            elif len(variable.shape)==1: #scalar
                dims = ["time",]
            else:
                dims = ["time",levd,"lat","lon"]
        if meta[0]=="hus":
            gridvar[gridvar<0] = 0.0
        if zonal and "lon" in dims:
            gridvar = np.nanmean(gridvar,axis=-1)
            dims.remove("lon")
        meta.append(tuple(dims))
        outvar = gridvar
        
    elif mode=="synchronous":
        if (ntru+1)*(ntru+2) in variable.shape: #spectral variable
            if len(variable.shape)==3: #Include lev
                nlevs = variable.shape[1]
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes*nlevs,variable.shape[2])))
                           )
                gridshape = (ntimes,nlevs,nlat,nlon)
                dims = ["time",levd,"lat","lon"]
            else:
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes,variable.shape[1])))
                           )
                gridshape = (ntimes,nlat,nlon)
                dims = ["time","lat","lon"]
            gridvar = pyfft.sp2gp(spvar,nlat,nlon,ntru,int(physfilter))
            gridvar = np.reshape(np.transpose(gridvar),gridshape)
            gridvar = np.roll(gridvar,nlon//2,axis=-1)
        else: #grid variable
            gridvar = variable
            if len(variable.shape)==3:
                dims = ["time","lat","lon"]
            elif len(variable.shape)==2: #column
                dims = ["time",levd]
            elif len(variable.shape)==1: #scalar
                dims = ["time",]
            else:
                dims = ["time",levd,"lat","lon"]
        if meta[0]=="hus":
            gridvar[gridvar<0] = 0.0
        if not presync and "lat" in dims:
            lon,lat,tlgridvar = gcmt.eq2tl(gridvar,lon,lat,substellar=substellarlon,
                                           polemethod='interp') #fine bc all vectors are derived
        else:
            tlgridvar = gridvar
        
        if zonal and "lon" in dims:
            tlgridvar = np.nanmean(tlgridvar,axis=-1)
            dims.remove("lon")
        meta.append(tuple(dims))
        outvar = tlgridvar
        
    elif mode=="spectral":
        if (ntru+1)*(ntru+2) in variable.shape: #spectral variable
            specvar = variable
            if len(variable.shape)==3:
                dims = ("time",levd,"modes","complex")
            else:
                dims = ("time","modes","complex")
        else:
            if len(variable.shape)==4: #Include lev
                nlevs = variable.shape[1]
                ntimes = variable.shape[0]
                gpvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes*nlevs,nlat,nlon)))
                           )
                dims = ("time",levd,"modes","complex")
            elif len(variable.shape)==2: #column
                outvar = variable
                dims = ("time",levd)
                meta.append(dims)
            elif len(variable.shape)==1: #scalar
                outvar = variable
                dims = ("time",)
                meta.append(dims)
            else:
                ntimes = variable.shape[0]
                gpvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes,nlat,nlon)))
                           )
                dims = ("time","modes","complex")
            if "modes" in dims:
                spvar = pyfft.gp2sp(gpvar,nlat,nlon,ntru,int(physfilter))
                specvar = np.transpose(spvar)
        if "modes" in dims:
            shape = list(specvar.shape)
            shape[-1] //= 2
            shape.append(2)
            shape = tuple(shape)
            specvar = np.reshape(specvar,shape)
            meta.append(dims)
            outvar = specvar
        
    elif mode=="fourier":
        if (ntru+1)*(ntru+2) in variable.shape: #spectral variable
            if len(variable.shape)==3: #Include lev
                nlevs = variable.shape[1]
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes*nlevs,variable.shape[2])))
                           )
                fcshape = (ntimes,nlevs,nlat,nlon//2,2)
                dims = ["time",levd,"lat","fourier","complex"]
            else:
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes,variable.shape[1])))
                           )
                fcshape = (ntimes,nlat,nlon//2,2)
                dims = ["time","lat","fourier","complex"]
            fcvar = pyfft.sp3fc(spvar,nlat,nlon,ntru,int(physfilter))
            fouriervar = np.reshape(np.transpose(fcvar),fcshape)
        else: #grid variable
            if len(variable.shape)==4: #include lev
                nlevs = variable.shape[1]
                ntimes = variable.shape[0]
                gpvar = np.asfortranarray(
                           np.transpose(np.reshape(variable/1.4142135623730951,
                                                   (ntimes*nlevs,nlat,nlon)))
                           )
                fcshape = (ntimes,nlevs,nlat,nlon//2,2)
                dims = ["time",levd,"lat","fourier","complex"]
            elif len(variable.shape)==2: #column
                fouriervar = variable
                dims = ["time",levd]
            elif len(variable.shape)==1: #scalar
                fouriervar = variable
                dims = ["time",]
            else:
                ntimes = variable.shape[0]
                gpvar = np.asfortranarray(
                           np.transpose(np.reshape(variable/1.4142135623730951,
                                                   (ntimes,nlat,nlon)))
                           )
                fcshape = (ntimes,nlat,nlon//2,2)
                dims = ["time","lat","fourier","complex"]
            if "fourier" in dims:
                fcvar = pyfft.gp3fc(gpvar)
                fouriervar = np.reshape(np.transpose(fcvar),fcshape)
        meta.append(tuple(dims))
        outvar = fouriervar
        
    elif mode=="syncfourier":
        #First transform into synchronous coordinate space
        if (ntru+1)*(ntru+2) in variable.shape: #spectral variable
            if len(variable.shape)==3: #Include lev
                nlevs = variable.shape[1]
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes*nlevs,variable.shape[2])))
                           )
                gridshape = (ntimes,nlevs,nlat,nlon)
                dims = ["time",levd,"lat","lon"]
            else:
                ntimes = variable.shape[0]
                spvar = np.asfortranarray(
                           np.transpose(np.reshape(variable,
                                                   (ntimes,variable.shape[1])))
                           )
                gridshape = (ntimes,nlat,nlon)
                dims = ["time","lat","lon"]
            gridvar = pyfft.sp2gp(spvar,nlat,nlon,ntru,int(physfilter))
            gridvar = np.reshape(np.transpose(gridvar),gridshape)
            gridvar = np.roll(gridvar,nlon//2,axis=-1)
        else: #grid variable
            gridvar = variable
            if len(variable.shape)==3:
                dims = ["time","lat","lon"]
            elif len(variable.shape)==2: #column
                dims = ["time",levd]
            elif len(variable.shape)==1: #scalar
                dims = ["time",]
            else:
                dims = ["time",levd,"lat","lon"]
        if meta[0]=="hus":
            gridvar[gridvar<0] = 0.0
        if zonal and "lon" in dims:
            gridvar = np.nanmean(gridvar,axis=-1)
            dims.remove("lon")
        
        if not presync and "lat" in dims:
            lon,lat,tlgridvar = gcmt.eq2tl(gridvar,lon,lat,substellar=substellarlon,
                                           polemethod='interp') #fine bc all vectors are derived
        else:
            tlgridvar = gridvar
        #Next we want to reshape things so that parallel meridians link up to form circles.
        #This will leave us with half the longitudes, and twice the latitudes.
        
        #0 degrees "latitude" fourier coefficients will be the fourier transform along the 
        #substellar polar meridian, while 90 degrees "latitude" will be the transform along
        #the equatorial meridian.

        if "lat" in dims:
            rottlgridvar = np.zeros(tlgridvar.shape)
            for jlon in range(nlat):
                rottlgridvar[...,jlon,:nlat] = tlgridvar[...,jlon]
                rottlgridvar[...,jlon,nlat:] = tlgridvar[...,jlon+nlat]    
            
            #Compute fourier coefficients along our new "longitudes"
            if len(rottlgridvar.shape)==4: #include lev
                nlevs = rottlgridvar.shape[1]
                ntimes = rottlgridvar.shape[0]
                gpvar = np.asfortranarray(
                        np.transpose(np.reshape(rottlgridvar/1.4142135623730951,
                                                (ntimes*nlevs,nlat,nlon)))
                        )
                fcshape = (ntimes,nlevs,nlat,nlon//2,2)
                dims = ["time",levd,"lat","fourier","complex"]
            else:
                ntimes = rottlgridvar.shape[0]
                gpvar = np.asfortranarray(
                        np.transpose(np.reshape(rottlgridvar/1.4142135623730951,
                                                (ntimes,nlat,nlon)))
                        )
                fcshape = (ntimes,nlat,nlon//2,2)
                dims = ["time","lat","fourier","complex"]
            fcvar = pyfft.gp3fc(gpvar)
            fouriervar = np.reshape(np.transpose(fcvar),fcshape)
        else:
            fouriervar = tlgridvar
        meta.append(tuple(dims))
        outvar = fouriervar
        
    else:
        raise Exception("Invalid output mode selected")
                
    return (outvar,meta)
    

def _transformvectorvar(lon,uvar,vvar,umeta,vmeta,lats,nlon,nlev,ntru,ntime,mode='grid',
                        substellarlon=180.0,physfilter=False,zonal=False,radius=6371220.0):
    '''Ensure a variable is in a given horizontal mode.
    
    Parameters
    ----------
    lon : array-like
        Longitude array, in degrees
    uvar : array-like
        U-axis data array from dataset (e.g. divergence, or u-wind)
    vvar : array-like
        V-axis data array from dataset (e.g. vorticity. or v-wind)
    meta : list
        Meta array from dataset
    lats : array-like 
        Latitude array
    nlon : int 
        Number of longitudes
    nlev : int 
        Number of vertical levels
    ntru : int 
        Truncation wavenumber
    ntime : int 
        Number of output frames
    mode : str, optional
        Horizontal output mode. Can be 'grid', meaning the Gaussian latitude-longitude grid used
        in ExoPlaSim, 'spectral', meaning spherical harmonics, 
        'fourier', meaning Fourier coefficients and latitudes, 'synchronous', meaning a
        Gaussian latitude-longitude grid in the synchronous coordinate system defined in
        Paradise, et al (2021), with the north pole centered on the substellar point, or
        'syncfourier', meaning Fourier coefficients computed along the dipolar meridians in the
        synchronous coordinate system (e.g. the substellar-antistellar-polar meridian, which is 0 degrees,
        or the substellar-evening-antistellar-morning equatorial meridian, which is 90 degrees). Because this
        will get assigned to the original latitude array, that will become -90 degrees for the polar
        meridian, and 0 degrees for the equatorial meridian, identical to the typical equatorial coordinate
        system.
    zonal : bool, optional
        For grid modes ("grid" and "synchronous"), compute and output zonal means
    substellarlon : float, optional
        If mode='synchronous', the longitude of the substellar point in equatorial coordinates,
        in degrees
    physfilter : bool, optional
        Whether or not a physics filter should be used when transforming spectral variables to
        Fourier or grid domains
        
    Returns
    -------
    numpy.ndarray
        Transformed array
    '''
    

            
    if np.nanmax(lats)>10: #Dealing with degrees, not radians
        rlats = lats*np.pi/180.0
    else:
        rlats = lats[:]
        
    nlat = len(rlats)
    
    pyfft = _fftmodule(nlon)
    
        
    rdcostheta = radius/np.cos(rlats)
    costhetadr = np.cos(rlats)/radius
    
    if nlev in uvar.shape:
        levd = "lev"
    elif nlev+1 in uvar.shape:
        levd = "levp"
    
    if mode=="grid":
        if (ntru+1)*(ntru+2) in uvar.shape: #spectral variable
            if len(uvar.shape)==3: #Include lev
                nlevs = uvar.shape[1]
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes*nlevs,uvar.shape[2])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes*nlevs,vvar.shape[2])))
                           )
                gridshape = (ntimes,nlevs,nlat,nlon)
                dims = ["time",levd,"lat","lon"]
            else:
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes,uvar.shape[1])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes,vvar.shape[1])))
                           )
                gridshape = (ntimes,nlat,nlon)
                dims = ["time","lat","lon"]
            griduvar,gridvvar = pyfft.spvgp(spuvar,spvvar,rdcostheta,nlon,ntru,int(physfilter))
            griduvar = np.reshape(np.transpose(griduvar),gridshape)
            gridvvar = np.reshape(np.transpose(gridvvar),gridshape)
            griduvar = np.roll(griduvar,nlon//2,axis=-1)
            gridvvar = np.roll(gridvvar,nlon//2,axis=-1)
        else: #grid variable
            griduvar = uvar
            gridvvar = vvar
            if len(uvar.shape)==3:
                dims = ["time","lat","lon"]
            else:
                dims = ["time",levd,"lat","lon"]
        if zonal:
            griduvar = np.nanmean(griduvar,axis=-1)
            gridvvar = np.nanmean(gridvvar,axis=-1)
            dims.remove("lon")
        umeta.append(tuple(dims))
        vmeta.append(tuple(dims))
        outuvar = griduvar
        outvvar = gridvvar
        
    elif mode=="synchronous":
        if (ntru+1)*(ntru+2) in uvar.shape: #spectral variable
            if len(uvar.shape)==3: #Include lev
                nlevs = uvar.shape[1]
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes*nlevs,uvar.shape[2])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes*nlevs,vvar.shape[2])))
                           )
                gridshape = (ntimes,nlevs,nlat,nlon)
                dims = ["time",levd,"lat","lon"]
            else:
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes,uvar.shape[1])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes,vvar.shape[1])))
                           )
                gridshape = (ntimes,nlat,nlon)
                dims = ["time","lat","lon"]
            griduvar, gridvvar = pyfft.spvgp(spuvar,spvvar,rdcostheta,nlon,ntru,int(physfilter))
            griduvar = np.reshape(np.transpose(griduvar),gridshape)
            gridvvar = np.reshape(np.transpose(gridvvar),gridshape)
            griduvar = np.roll(griduvar,nlon//2,axis=-1)
            gridvvar = np.roll(gridvvar,nlon//2,axis=-1)
        else: #grid uvar
            griduvar = uvar
            gridvvar = vvar
            if len(uvar.shape)==3:
                dims = ["time","lat","lon"]
            else:
                dims = ["time",levd,"lat","lon"]
        lon,lat,tlgriduvar,tlgridvvar = gcmt.eq2tl_uv(griduvar,gridvvar,lon,lats,
                                                      substellar=substellarlon)
        
        if zonal:
            tlgriduvar = np.nanmean(tlgriduvar,axis=-1)
            tlgridvvar = np.nanmean(tlgridvvar,axis=-1)
            dims.remove("lon")
        umeta.append(tuple(dims))
        vmeta.append(tuple(dims))
        outuvar = tlgriduvar
        outvvar = tlgridvvar
        
    elif mode=="spectral":
        if (ntru+1)*(ntru+2) in uvar.shape: #spectral variable
            specuvar = uvar
            specvvar = vvar
            if len(uvar.shape)==3:
                dims = ("time",levd,"modes","complex")
            else:
                dims = ("time","modes","complex")
        else:
            if len(uvar.shape)==4: #Include lev
                nlevs = uvar.shape[1]
                ntimes = uvar.shape[0]
                gpuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes*nlevs,nlat,nlon)))
                           )
                gpvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes*nlevs,nlat,nlon)))
                           )
                dims = ("time",levd,"modes","complex")
            else:
                
                ntimes = uvar.shape[0]
                gpuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes,nlat,nlon)))
                           )
                gpvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes,nlat,nlon)))
                           )
                dims = ("time","modes","complex")
            spuvar,spvvar = pyfft.gpvsp(gpuvar,gpvvar,costhetadr,ntru,int(physfilter))
            specuvar = np.transpose(spuvar)
            specvvar = np.transpose(spvvar)
        shape = list(specuvar.shape)
        shape[-1] //= 2
        shape.append(2)
        shape = tuple(shape)
        specuvar = np.reshape(specuvar,shape)
        specvvar = np.reshape(specvvar,shape)
        
        umeta.append(dims)
        vmeta.append(dims)
        outuvar = specuvar
        outvvar = specvvar
        
    elif mode=="fourier":
        if (ntru+1)*(ntru+2) in uvar.shape: #spectral variable
            if len(uvar.shape)==3: #Include lev
                nlevs = uvar.shape[1]
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes*nlevs,uvar.shape[2])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes*nlevs,vvar.shape[2])))
                           )
                fcshape = (ntimes,nlevs,nlat,nlon//2,2)
                dims = ["time",levd,"lat","fourier","complex"]
            else:
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes,uvar.shape[1])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes,vvar.shape[1])))
                           )
                fcshape = (ntimes,nlat,nlon//2,2)
                dims = ["time","lat","fourier","complex"]
            gpuvar, gpvvar = pyfft.spvgp(spuvar,spvvar,rdcostheta,nlon,ntru,int(physfilter))
            fcuvar = pyfft.gp3fc(gpuvar)
            fcvvar = pyfft.gp3fc(gpvvar)
            fourieruvar = np.reshape(np.transpose(fcuvar),fcshape)
            fouriervvar = np.reshape(np.transpose(fcvvar),fcshape)
        else: #grid variable
            if len(uvar.shape)==4: #include lev
                nlevs = uvar.shape[1]
                ntimes = uvar.shape[0]
                gpuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar/1.4142135623730951,
                                                    (ntimes*nlevs,nlat,nlon)))
                           )
                gpvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar/1.4142135623730951,
                                                    (ntimes*nlevs,nlat,nlon)))
                           )
                fcshape = (ntimes,nlevs,nlat,nlon//2,2)
                dims = ["time",levd,"lat","fourier","complex"]
            else:
                ntimes = uvar.shape[0]
                gpuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar/1.4142135623730951,
                                                    (ntimes,nlat,nlon)))
                           )
                gpvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar/1.4142135623730951,
                                                    (ntimes,nlat,nlon)))
                           )
                fcshape = (ntimes,nlat,nlon//2,2)
                dims = ["time","lat","fourier","complex"]
            fcuvar = pyfft.gp3fc(gpuvar)
            fcvvar = pyfft.gp3fc(gpvvar)
            fourieruvar = np.reshape(np.transpose(fcuvar),fcshape)
            fouriervvar = np.reshape(np.transpose(fcvvar),fcshape)
        umeta.append(tuple(dims))
        vmeta.append(tuple(dims))
        outuvar = fourieruvar
        outvvar = fouriervvar
        
    elif mode=="syncfourier":
        #First transform into synchronous coordinate space
        if (ntru+1)*(ntru+2) in uvar.shape: #spectral variable
            if len(uvar.shape)==3: #Include lev
                nlevs = uvar.shape[1]
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes*nlevs,uvar.shape[2])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes*nlevs,vvar.shape[2])))
                           )
                gridshape = (ntimes,nlevs,nlat,nlon)
                dims = ["time",levd,"lat","lon"]
            else:
                ntimes = uvar.shape[0]
                spuvar = np.asfortranarray(
                            np.transpose(np.reshape(uvar,
                                                    (ntimes,uvar.shape[1])))
                           )
                spvvar = np.asfortranarray(
                            np.transpose(np.reshape(vvar,
                                                    (ntimes,vvar.shape[1])))
                           )
                gridshape = (ntimes,nlat,nlon)
                dims = ["time","lat","lon"]
            griduvar, gridvvar = pyfft.spvgp(spuvar,spvvar,rdcostheta,nlon,ntru,int(physfilter))
            griduvar = np.reshape(np.transpose(griduvar),gridshape)
            gridvvar = np.reshape(np.transpose(gridvvar),gridshape)
            griduvar = np.roll(griduvar,nlon//2,axis=-1)
            gridvvar = np.roll(gridvvar,nlon//2,axis=-1)
        else: #grid uvar
            griduvar = uvar
            gridvvar = vvar
            if len(uvar.shape)==3:
                dims = ["time","lat","lon"]
            else:
                dims = ["time",levd,"lat","lon"]
        lon,lat,tlgriduvar,tlgridvvar = gcmt.eq2tl_uv(griduvar,gridvvar,lon,lats,
                                                      substellar=substellarlon)
        #Next we want to reshape things so that parallel meridians link up to form circles.
        #This will leave us with half the longitudes, and twice the latitudes.
        
        #0 degrees "latitude" fourier coefficients will be the fourier transform along the 
        #substellar polar meridian, while 90 degrees "latitude" will be the transform along
        #the equatorial meridian.

        rottlgriduvar = np.zeros(tlgriduvar.shape)
        rottlgridvvar = np.zeros(tlgridvvar.shape)
        for jlon in range(nlat):
            rottlgriduvar[...,jlon,:nlat] = tlgriduvar[...,jlon]
            rottlgriduvar[...,jlon,nlat:] = tlgriduvar[...,jlon+nlat]
            rottlgridvvar[...,jlon,:nlat] = tlgridvvar[...,jlon]
            rottlgridvvar[...,jlon,nlat:] = tlgridvvar[...,jlon+nlat]    
        
        #Compute fourier coefficients along our new "longitudes"
        if len(rottlgriduvar.shape)==4: #include lev
            nlevs = rottlgriduvar.shape[1]
            ntimes = rottlgriduvar.shape[0]
            gpuvar = np.asfortranarray(
                        np.transpose(np.reshape(rottlgriduvar/1.4142135623730951,
                                                (ntimes*nlevs,nlat,nlon)))
                       )
            gpvvar = np.asfortranarray(
                        np.transpose(np.reshape(rottlgridvvar/1.4142135623730951,
                                                (ntimes*nlevs,nlat,nlon)))
                       )
            fcshape = (ntimes,nlevs,nlat,nlon//2,2)
            dims = ["time",levd,"lat","fourier","complex"]
        else:
            ntimes = rottlgriduvar.shape[0]
            gpuvar = np.asfortranarray(
                        np.transpose(np.reshape(rottlgriduvar/1.4142135623730951,
                                                (ntimes,nlat,nlon)))
                       )
            gpvvar = np.asfortranarray(
                        np.transpose(np.reshape(rottlgridvvar/1.4142135623730951,
                                                (ntimes,nlat,nlon)))
                       )
            fcshape = (ntimes,nlat,nlon//2,2)
            dims = ["time","lat","fourier","complex"]
        fcuvar = pyfft.gp3fc(gpuvar)
        fcvvar = pyfft.gp3fc(gpvvar)
        fourieruvar = np.reshape(np.transpose(fcuvar),fcshape)
        fouriervvar = np.reshape(np.transpose(fcvvar),fcshape)
        umeta.append(tuple(dims))
        vmeta.append(tuple(dims))
        outuvar = fourieruvar
        outvvar = fouriervvar
        
    else:
        raise Exception("Invalid output mode selected")
                
    return (outuvar,outvvar,umeta,vmeta)
    

def dataset(filename, variablecodes, mode='grid', zonal=False, substellarlon=180.0, physfilter=False,
            radius=1.0,gravity=9.80665,gascon=287.0,logfile=None):
    '''Read a raw output file, and construct a dataset.
    
    Parameters
    ----------
    filename : str
        Path to the raw output file
    variablecodes : array-like
        list of variables to include. Can be the integer variable codes from the burn7 postprocessor
        conventions (as either strings or integers), or the short variable name strings 
        (e.g. 'rlut'), or a combination of the two.
    mode : str, optional
        Horizontal output mode. Can be 'grid', meaning the Gaussian latitude-longitude grid used
        in ExoPlaSim, 'spectral', meaning spherical harmonics, 
        'fourier', meaning Fourier coefficients and latitudes, 'synchronous', meaning a
        Gaussian latitude-longitude grid in the synchronous coordinate system defined in
        Paradise, et al (2021), with the north pole centered on the substellar point, or
        'syncfourier', meaning Fourier coefficients computed along the dipolar meridians in the
        synchronous coordinate system (e.g. the substellar-antistellar-polar meridian, which is 0 degrees,
        or the substellar-evening-antistellar-morning equatorial meridian, which is 90 degrees). Because this
        will get assigned to the original latitude array, that will become -90 degrees for the polar
        meridian, and 0 degrees for the equatorial meridian, identical to the typical equatorial coordinate
        system.
    zonal : bool, optional
        For grid modes ("grid" and "synchronous"), compute and output zonal means
    substellarlon : float, optional
        If mode='synchronous', the longitude of the substellar point in equatorial coordinates,
        in degrees
    physfilter : bool, optional
        Whether or not a physics filter should be used when transforming spectral variables to
        Fourier or grid domains
    radius : float, optional
        Planet radius in Earth radii
    gravity : float, optional
        Surface gravity in m/s^2.
    gascon : float, optional
        Specific gas constant for dry gas (R$_d$) in J/kg/K.  
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
        
    Returns
    -------
    dict
        Dictionary of extracted variables
    '''
    
    plarad = radius*6371220.0 #convert Earth radii to metres
    
    rawdata = readfile(filename)
    
    
    lat = rawdata["lat"]
    lon = rawdata["lon"]
    lev = rawdata["lev"]
    time = rawdata["time"]
    
    nlat = len(lat)
    nlon = len(lon)
    nlev = len(lev)
    ntime = len(time)
    
    ntru = (nlon-1) // 3
    
    rdataset = {}
    
    windless=True #Once we get ua and va, this should be false
    
    rlat = lat*np.pi/180.0
    rlon = lon*np.pi/180.0
    colat = np.cos(rlat)
    
    #CODE 152 IS A PREREQUISITE OF THE READER, NOT OF A REQUEST, and the
    #difference is what this says out loud. Log surface pressure is read once
    #here, before any variable is looked at, and everything that follows
    #depends on it: the half- and full-level pressures, the surface pressure
    #the log reports, the horizontal gradients, and every derivation that uses
    #a pressure. So its absence is not "a variable could not be produced" --
    #the disposition `_logcollected` and `_DERIVATION_INPUTS` settle for that
    #-- it is a file this function cannot read at all, whatever was asked for.
    #It came back as a bare KeyError('152') from before the loop, which reads
    #as a request having gone wrong. world-k5db.
    if str(lnpscode) not in rawdata:
        raise Exception(
            "This file carries no code %s (log surface pressure) records. Every "
            "pressure level, every pressure field and every derivation that uses "
            "one is built from it before any requested variable is read, so it is "
            "a prerequisite of reading the file at all rather than a variable that "
            "could not be produced. Codes present: %s"
            %(lnpscode,", ".join(sorted((k for k in rawdata if k.isdigit()),key=int))))
    gridlnps,lnpsmeta = _transformvar(lon[:],lat[:],rawdata[str(lnpscode)][:],ilibrary[str(lnpscode)][:],nlat,nlon,
                                      nlev,ntru,ntime,mode='grid',substellarlon=substellarlon,
                                      physfilter=physfilter,zonal=False)
    dpsdx = np.zeros(gridlnps.shape)
    for jlat in range(nlat):
        dpsdx[...,jlat,:] = np.gradient(gridlnps[...,jlat,:],rlon*plarad*colat[jlat],axis=-1)
    dpsdy = np.gradient(gridlnps,rlat*plarad,axis=-2)
    gridps = np.exp(gridlnps)
    
    levp = np.zeros(nlev+1)
    levp[-1] = 1.0
    levp[1:-1] = 0.5*(lev[1:]+lev[0:-1])
    levp[0] = 0.5*lev[0]#-(levp[1]-lev[0])
    pa = gridps[:,np.newaxis,:,:] * lev[np.newaxis,:,np.newaxis,np.newaxis]
    hpa = gridps[:,np.newaxis,:,:] * levp[np.newaxis,:,np.newaxis,np.newaxis]
    
    meanpa = np.nanmean(pa,axis=(0,2,3))*1.0e-2
    meanhpa = np.nanmean(hpa,axis=(0,2,3))*1.0e-2
    
    _log(logfile,"Interface Pressure     Mid-Level Pressure")
    _log(logfile,"*****************************************") #%18s
    _log(logfile,"%14f hpa     ------------------"%(meanhpa[0]))
    for jlev in range(nlev):
        _log(logfile,"------------------     %14f hpa"%(meanpa[jlev]))
        _log(logfile,"%14f hpa     ------------------"%(meanhpa[jlev+1]))
    _log(logfile,"*****************************************") #%18s

    specmodes = np.zeros((ntru+1)*(ntru+2))
    
    w=0
    for m in range(ntru+1):
        for n in range(m,ntru+1):
            specmodes[w  ] = n
            specmodes[w+1] = n
            w+=2
    
    # THE POTENTIAL-TEMPERATURE DERIVATION IS SHARED ACROSS ITERATIONS OF THE
    # LOOP BELOW, and these two names are how. Deriving either level's theta
    # builds both, so whichever of codes 279 and 280 is asked for second reuses
    # the first's arrays instead of recomputing them.
    # They hold the RAW arrays and not the transformed ones on purpose:
    # `rdataset` carries the transformed copy, and handing that back to
    # `_transformvar` would transform it twice. Bound here rather than only in
    # the arm that fills them, so the dependence between iterations is stated
    # where a reader meets the loop, and so the reusing arm cannot be reached
    # with the names unbound whatever `rdataset` happens to contain.
    thetah = None
    theta  = None

    for key in variablecodes:
        '''Collect metadata from our built-in list, and extract 
        the variable data if it already exists; if not set a flag
        that we need to derive it.'''
        #ONE resolution for all three spellings of a request; `_resolvekey` says
        #why the branch on `type(key)` that used to be here was the defect.
        #After this line `key` is always the integer code as a string and
        #`meta[0]` is always the variable's name.
        key,meta = _resolvekey(key)
        if key in rawdata:
            variable = rawdata[key][:]
            derived=False
        else:
            derived=True
        #_log(logfile,meta)
        meta.append(key)
        #_log(logfile,meta)
        #_log(logfile,meta,derived,rawdata.keys())
        if not derived:
            #_log(logfile,"Found variable; no need to derive: %s"%meta[0])
            variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
            rdataset[meta[0]]= [variable,meta]
            _logcollected(logfile,rdataset,meta,key)
        else: #derived=True       
        
            # Add in derived variables
            #_log(logfile,nlat,nlon,ntru,nlevs*ntimes)
            #ta = pyfft.sp2gp(np.asfortranarray(np.transpose(np.reshape(data["130"],(ntimes*nlevs,data["130"].shape[-1])))),
                             #nlat,nlon,ntru,int(physfilter))
            #ta = np.reshape(np.transpose(ta),(ntimes,nlevs,nlat,nlon))
            
            #data["ta"] = ta
            
            #An arm whose inputs are not in this raw is REPORTED and skipped;
            #`_DERIVATION_INPUTS` above has the table and the argument.
            missing = _missingderivationinputs(rawdata,key)
            if missing:
                _lognotderived(logfile,meta,key,missing)
                continue
            
            if key==str(ucode): #ua
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[key][:]
                    umeta.append(key)
                    vmeta = ilibrary[str(vcode)][:]
                    ua,va,meta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode=mode,substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=zonal,
                                                            radius=plarad)
                    windless = False
                else:
                    meta=umeta[:-1]
                    meta.append(key)
                    meta.append(umeta[-1])
                rdataset[meta[0]] = [ua,meta]
            elif key==str(vcode): #va
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[key][:]
                    vmeta.append(key)
                    ua,va,umeta,meta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode=mode,substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=zonal,
                                                            radius=plarad)
                    windless = False
                else:
                    meta=vmeta[:-1]
                    meta.append(key)
                    meta.append(vmeta[-1])
                rdataset[meta[0]] = [va,meta]
            elif key==str(spdcode): #spd
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[str(vcode)][:]
                    ua,va,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode=mode,substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=zonal,
                                                            radius=plarad)
                    windless = False
                meta = ilibrary[key][:]
                meta.append(key)
                meta.append(umeta[-1])
                spd = np.sqrt(ua**2+va**2)
                rdataset[meta[0]] = [spd,meta]
                
            elif key==str(dpsdxcode): #dpsdx
                meta = ilibrary[key][:]
                meta.append(key)
                variable = gridps*dpsdx
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(dpsdycode): #dpsdy
                meta = ilibrary[key][:]
                meta.append(key)
                variable = gridps*dpsdy
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(preccode): #precipiation
                # prc + prl
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["142"][:]+rawdata["143"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(ntopcode): #Net top radiation
                # rst + rlut
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["178"][:]+rawdata["179"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(nbotcode): #Net bottom radiation
                # rss + rls
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["176"][:]+rawdata["177"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(nheatcode): #Net heat flux
                # Melt*L*rho + rss + rls + hfss + hfls
                meta = ilibrary[key][:]
                meta.append(key)
                variable = (rawdata["218"][:]*L_TIMES_RHOH2O +rawdata["176"][:] + rawdata["177"][:]
                           +rawdata["146"][:] + rawdata["147"][:])
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(nh2ocode): #Net water flux
                # evap - mrro + precip
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["182"][:] - rawdata["160"][:] + rawdata["142"][:] + rawdata["143"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(wcode): #Omega? vertical air velocity in Pa/s
                # w = p(j)*(u(i,j)*dpsdx(i,j)+v(i,j)*dpsdy(i,j)) 
                  #   - deltap(j)*(div(i,j)+u(i,j)*dpsdx(i,j)+v(i,j)*dpsdy(i,j))
                  
                
                #get pa
                #if "ps" in rdataset:
                    #ps,pmeta = _transformvar(lon[:],lat[:],rdataset["ps"][0][:],rdataset["ps"][1][:],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #else:
                    #ps,pmeta = _transformvar(lon[:],lat[:],gridps,ilibrary["134"],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #pa = ps[:,np.newaxis,:,:]*lev[np.newaxis,:,np.newaxis,np.newaxis]
                #We already got pa
                  
                if not windless:
                    uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta[:],vmeta[:],lat,
                                                            nlon,nlev,ntru,
                                                            ntime,mode='grid',radius=plarad,
                                                            substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=False)
                    dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                             mode='grid',substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                else:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[str(vcode)][:]
                    uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode='grid',radius=plarad,
                                                            substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=False)
                    dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                             mode='grid',substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                    
                # VECTORISED 2026-08-18. This was a triple loop over (time, lat, lon) that
                # called np.append twice and cumulative_trapezoid once per GRID CELL --
                # 1.49e6 iterations for one T42 orbit, and np.append reallocates and copies
                # its whole result every call. Profiling one orbit put 246 s of 412 s in
                # np.append alone. The arithmetic below is identical, column by column; only
                # the integration is done on the level axis for the whole array at once.
                _gx = uu*dpsdx[:,np.newaxis,:,:] + vv*dpsdy[:,np.newaxis,:,:]
                _z0 = np.zeros((ntime,1,nlat,nlon))
                wap = pa*_gx - scipy.integrate.cumulative_trapezoid(
                            np.concatenate((_z0, dv+_gx), axis=1),
                            x=np.concatenate((_z0, pa), axis=1), axis=1)
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],wap,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                # NO CONVERSION. This divided by 100 to give hPa/s while the
                # entry for code 135 above declares `Pa s-1`, so the field was
                # a hundred times smaller than its own label said and than the
                # CF canonical unit for lagrangian_tendency_of_air_pressure.
                # Measured before the fix: an RMS of 2.6e-4 Pa/s where the run's
                # own divergence field implies 7e-2, correlating at 0.95 to 0.98
                # against omega rebuilt from continuity with a fitted scale of
                # 94. `ps` and `psl` are converted AND labelled hPa; this one
                # was converted and not labelled. world-w51.
                rdataset[meta[0]] = [variable,meta]
                
            elif key==str(wzcode): #Vertical wind wa
                # wa = -omega * gascon * ta / (grav * pa)
                
                #get pa
                #if "ps" in rdataset:
                    #ps,pmeta = _transformvar(lon[:],lat[:],rdataset["ps"][0][:],rdataset["ps"][1][:],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #else:
                    #ps,pmeta = _transformvar(lon[:],lat[:],gridps,ilibrary["134"],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #pa = ps[:,np.newaxis,:,:]*lev[np.newaxis,:,np.newaxis,np.newaxis]
                #We already got pa
                
                if "wap" in rdataset:
                    omega = rdataset["wap"][0]
                else:
                    if not windless:
                        uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta[:],vmeta[:],
                                                                lat,nlon,nlev,ntru,
                                                                ntime,mode='grid',radius=plarad,
                                                                substellarlon=substellarlon,
                                                                physfilter=physfilter,zonal=False)
                        dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                                  mode='grid',substellarlon=substellarlon,
                                                  physfilter=physfilter,zonal=False)
                    else:
                        div  = rawdata[str(divcode)][:]
                        vort = rawdata[str(vortcode)][:]
                        umeta = ilibrary[str(ucode)][:]
                        vmeta = ilibrary[str(vcode)][:]
                        uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                                ntime,mode='grid',radius=plarad,
                                                                substellarlon=substellarlon,
                                                                physfilter=physfilter,zonal=False)
                        dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                                  mode='grid',substellarlon=substellarlon,
                                                  physfilter=physfilter,zonal=False)
                    # VECTORISED 2026-08-18. This was a triple loop over (time, lat, lon) that
                    # called np.append twice and cumulative_trapezoid once per GRID CELL --
                    # 1.49e6 iterations for one T42 orbit, and np.append reallocates and copies
                    # its whole result every call. Profiling one orbit put 246 s of 412 s in
                    # np.append alone. The arithmetic below is identical, column by column; only
                    # the integration is done on the level axis for the whole array at once.
                    _gx = uu*dpsdx[:,np.newaxis,:,:] + vv*dpsdy[:,np.newaxis,:,:]
                    _z0 = np.zeros((ntime,1,nlat,nlon))
                    omega = pa*_gx - scipy.integrate.cumulative_trapezoid(
                                np.concatenate((_z0, dv+_gx), axis=1),
                                x=np.concatenate((_z0, pa), axis=1), axis=1)
                omega,wmeta = _transformvar(lon[:],lat[:],omega,vmeta,nlat,nlon,nlev,ntru,ntime,mode='grid',
                                            substellarlon=substellarlon,physfilter=physfilter)
                if "ta" in rdataset:
                    ta,tameta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode='grid',substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    ta,tameta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],
                                              nlat,nlon,nlev,ntru,ntime,mode='grid',
                                              substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                
                
                wa = -omega*gascon*ta / (gravity*pa)
                meta = ilibrary[key][:]
                meta.append(key)
                wa,meta = _transformvar(lon[:],lat[:],wa,meta,nlat,nlon,
                                        nlev,ntru,ntime,mode=mode,
                                        substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]] = [wa,meta]
                
            elif key==str(pscode): #surface pressure (hPa)
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],gridps*1.0e-2,meta,nlat,nlon,
                                              nlev,ntru,ntime,
                                              mode=mode,substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(vpotcode): #Velocity potential (psi)
                meta = ilibrary[key][:]
                meta.append(key)
                vdiv,vmeta = _transformvar(lon[:],lat[:],rawdata[str(divcode)][:],
                                           meta,nlat,nlon,
                                           nlev,ntru,ntime,mode='spectral',substellarlon=substellarlon,
                                           physfilter=physfilter,zonal=False) #Need it to be spectral
                vdivshape = list(vdiv.shape[:-1])
                vdivshape[-1]*=2
                vdivshape = tuple(vdivshape)
                vdiv = np.reshape(vdiv,vdivshape)
                vpot = np.zeros(vdiv.shape)
                modes = np.resize(specmodes,vdiv.shape)
                vpot[...,2:] = vdiv[...,2:] * plarad**2/(modes**2+modes)[...,2:]

                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],vpot,meta,
                                              nlat,nlon,nlev,ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(stfcode): #Streamfunction (stf)
                if mode in ("fourier","spectral","syncfourier"):
                    if mode in ("fourier","spectral"):
                        tempmode = "grid"
                    else:
                        tempmode = "synchronous"
                else:
                    tempmode = mode
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[str(vcode)][:]
                    ua,va,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,
                                                            lat,nlon,nlev,ntru,
                                                            ntime,mode=tempmode,
                                                            substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=False,
                                                            radius=plarad)
                    windless = False
                else:
                    ua,va,umeta2,vmeta2 = _transformvectorvar(lon[:],div,vort,umeta,vmeta,
                                                              lat,nlon,nlev,ntru,
                                                              ntime,mode=tempmode,
                                                              substellarlon=substellarlon,
                                                              physfilter=physfilter,zonal=False,
                                                              radius=plarad)
                                                              
                #svort,smeta = _transformvar(lon[:],lat[:],rawdata[str(vortcode)][:],
                                            #ilibrary[str(vortcode)][:],nlat,
                                            #nlon,nlev,ntru,ntime,mode='spectral',
                                            #substellarlon=substellarlon,physfilter=physfilter,
                                            #zonal=False) #Need it to be spectral
                #svortshape = list(svort.shape[:-1])
                #svortshape[-1]*=2
                #svortshape = tuple(svortshape)
                #svort = np.reshape(svort,svortshape)
                #stf = np.zeros(svort.shape)
                #modes = np.resize(specmodes,svort.shape)
                #stf[...,2:] = svort[...,2:] * plarad**2/(modes**2+modes)[...,2:]
                
                # VECTORISED 2026-08-18: same triple-loop pattern as the omega
                # branches above, integrated on the level axis instead.
                vadp = scipy.integrate.cumulative_trapezoid(va, x=pa, axis=1, initial=0.0)
                    
                prefactor = 2*np.pi*plarad*colat/gravity
                sign = 1 - 2*(tempmode=="synchronous") #-1 for synchronous, 1 for equatorial
                stf = sign*prefactor[np.newaxis,np.newaxis,:,np.newaxis]*vadp
            
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],stf,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal,presync=True)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(slpcode): #Sea-level pressure (slp)
                
                if "sg" in rdataset:
                    geopot,gmeta = _transformvar(lon[:],lat[:],rdataset["sg"][0][:],
                                                 ilibrary[str(geopotcode)][:],nlat,
                                                 nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                else:
                    geopot,gmeta = _transformvar(lon[:],lat[:],rawdata[str(geopotcode)][:],
                                                 ilibrary[str(geopotcode)][:],
                                                 nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                #temp should be bottom layer of atmospheric temperature
                
                if "ta" in rdataset:
                    tta,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    tta,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],nlat,
                                              nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                temp = tta[:,-1,...]
                
                #aph is half-level pressure
                #apf is full-level pressure
                aph = hpa[:,-1,...] #surface pressure
                apf =  pa[:,-1,...] #mid-layer pressure of bottom layer
                
                slp = np.zeros(geopot.shape)
                slp[abs(geopot)<1.0e-4] = aph[abs(geopot)<1.0e-4]
                
                mask = abs(geopot)>=1.0e-4
                alpha = gascon*RLAPSE_EARTH/gravity
                tstar = (1 + alpha*(aph[mask]/apf[mask]-1))*temp[mask]
                cold = tstar < PSL_COLD_GUARD_K_EARTH
                tstar[cold] = 0.5*(PSL_COLD_GUARD_K_EARTH+tstar[cold])
                tmsl = tstar + geopot[mask]*RLAPSE_EARTH/gravity
                ZPRT = geopot[mask] / (gascon*tstar)
                ZPRTAL = np.zeros(ZPRT.shape)
                mask2 = abs(tmsl-tstar)<1.0e-6
                mask3 = abs(tmsl-tstar)>=1.0e-6
                ZPRTAL[mask2] = 0.0
                alpha = gascon * (tmsl[mask3]-tstar[mask3])/geopot[mask][mask3]
                ZPRTAL[mask3] = ZPRT[mask3] * alpha
                slp[mask] = aph[mask] * np.exp(ZPRT*(1.0-ZPRTAL*(0.5-ZPRTAL/3.0)))
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],slp,meta,nlat,nlon,
                                              nlev,ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                                              
            elif key==str(geopotzcode): #Geopotential height 
                #we need temperature, humidity, half-level pressure
                if "hus" in rdataset:
                    qq,qmeta = _transformvar(lon[:],lat[:],rdataset["hus"][0][:],
                                             ilibrary[str(humcode)][:],nlat,nlon,
                                             nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                else:
                    qq,qmeta = _transformvar(lon[:],lat[:],rawdata[str(humcode)][:],ilibrary[str(humcode)][:],nlat,
                                             nlon,nlev,ntru,ntime,mode="grid",
                                             substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                qq[qq<0] = 0.0
                
                
                if "ta" in rdataset:
                    temp,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    temp,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],nlat,
                                               nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                if "sg" in rdataset:
                    oro,gmeta = _transformvar(lon[:],lat[:],rdataset["sg"][0][:],ilibrary[str(geopotcode)][:],nlat,
                                                 nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                else:
                    oro,gmeta = _transformvar(lon[:],lat[:],rawdata[str(geopotcode)][:],ilibrary[str(geopotcode)][:],
                                                 nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                gzshape = list(qq.shape)
                gzshape[1] = len(levp)
                gz = np.zeros(gzshape)
                
                gz[:,nlev,...] = oro[:] #bottom layer of geopotential Z is the orographic geopotential
                
                VTMP = RH2O/gascon - 1.0
                twolog2 = 2.0*np.log(2.0)
                
                if np.nanmax(qq)>=1.0e-14: #Non-dry atmosphere
                    for jlev in range(nlev-1,0,-1):
                        gz[:,jlev,...] = (gz[:,jlev+1,...]
                                        + gascon*temp[:,jlev,...]*(1.0+VTMP+qq[:,jlev,...])
                                                *np.log(hpa[:,jlev+1,...])/hpa[:,jlev,...])
                    gz[:,0,...] = gz[:,1,...] + gascon*temp[:,0,...]*(1.0+VTMP+qq[:,0,...])*twolog2
                    
                else: #Dry atmosphere
                    for jlev in range(nlev-1,0,-1):
                        gz[:,jlev,...] = (gz[:,jlev+1,...] + gascon*temp[:,jlev,...]
                                                             *np.log(hpa[:,jlev+1,...])/hpa[:,jlev,...])
                    gz[:,0,...] = gz[:,1,...] + gascon*temp[:,0,...]*twolog2
                
                gz *= 1.0/gravity
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],gz,meta,
                                              nlat,nlon,nlev,ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]

                
            elif key==str(rhumcode): #relative humidity (hur)
                
                if "ta" in rdataset:
                    temp,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    temp,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],nlat,
                                               nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                if "hus" in rdataset:
                    qq,qmeta = _transformvar(lon[:],lat[:],rdataset["hus"][0][:],ilibrary[str(humcode)][:],nlat,nlon,
                                             nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                else:
                    qq,qmeta = _transformvar(lon[:],lat[:],rawdata[str(humcode)][:],ilibrary[str(humcode)][:],nlat,
                                             nlon,nlev,ntru,ntime,mode="grid",
                                             substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                
                #ON THE MODEL'S OWN SATURATION BRANCH, ice below tmelt and liquid
                #at or above it, rather than on the liquid triple everywhere.
                #WORLD-HF12; the branch and its coefficients are in
                #`saturation_specific_humidity` above.
                zqsat  = saturation_specific_humidity(temp,pa,gascon)
                
                #A PERCENTAGE, and `ilibrary` says so. This is what the field
                #has always carried and what every consumer of it reads; what
                #was wrong is the units attribute, which declared `1`.
                rh     = qq/zqsat * 100.0
                
                rh[rh<0.0  ] =   0.0
                rh[rh>100.0] = 100.0
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],rh,meta,nlat,nlon,nlev,
                                              ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(hpresscode): #Half-level pressure
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],hpa,meta,nlat,nlon,
                                              nlev,ntru,ntime,mode=mode,
                                           substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(fpresscode): #Full-level pressure
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],pa,meta,
                                              nlat,nlon,nlev,ntru,ntime,mode=mode,
                                          substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(thetahcode) or key==str(thetafcode): #Potential temperature
                
                if thetah is not None: #already derived on an earlier iteration
                    # ONE `meta` FOR BOTH ARMS, AND IT IS NOT INHERITED. The
                    # half-level arm used to build `meta` while the full-level
                    # arm did not, which reads as the full-level array being
                    # labelled with whatever the previous iteration left. It is
                    # not: the head of this loop reassigns `meta` from
                    # `ilibrary[key]` on every turn, so the arm that omitted it
                    # was already answering with the metadata of the key it was
                    # asked for. Verified for both codes in both orders and with
                    # an unrelated code between them, in `dataset` and in
                    # `advancedDataset`, which carry this block identically.
                    # Building it once here keeps the two arms symmetric so the
                    # question does not have to be answered again -- world-yzhs.
                    meta = ilibrary[key][:]
                    meta.append(key)
                    if key==str(thetahcode):
                        variable,meta = _transformvar(lon[:],lat[:],thetah,meta,nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                    elif key==str(thetafcode):
                        variable,meta = _transformvar(lon[:],lat[:],theta,meta,nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                    rdataset[meta[0]]= [variable,meta]
                else:
                    
                    if "ta" in rdataset:
                        ta,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,
                                                 nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,
                                                 physfilter=physfilter,zonal=False)
                    else:
                        ta,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],
                                                 nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                    
                    if "ts" in rdataset:
                        tsurf,tsmeta = _transformvar(lon[:],lat[:],rdataset["ts"][0][:],ilibrary[str(tscode)][:],nlat,
                                                     nlon,nlev,ntru,ntime,mode="grid",
                                                     substellarlon=substellarlon,
                                                     physfilter=physfilter,zonal=False)
                    else:
                        tsurf,tsmeta = _transformvar(lon[:],lat[:],rawdata[str(tscode)][:],ilibrary[str(tscode)][:],
                                                     nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                     substellarlon=substellarlon,physfilter=physfilter,
                                                     zonal=False)
                    
                    thetah = np.zeros(hpa.shape)
                    theta  = np.zeros( pa.shape)
                    
                    kappa = 1.0/3.5
                    
                    for jlev in range(nlev-1):
                        thetah[:,jlev+1,...] = (0.5*(ta[:,jlev,...]+ta[:,jlev+1,...])
                                               *(gridps/hpa[:,jlev,...])**kappa)
                    thetah[:,nlev,...] = tsurf[:]
                    theta = 0.5*(thetah[:,:-1,...] + thetah[:,1:,...])
                    
                    meta = ilibrary[key][:]
                    meta.append(key)
                    if key==str(thetahcode):
                        variable,meta = _transformvar(lon[:],lat[:],thetah,meta,
                                                      nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                        rdataset[meta[0]]= [variable,meta]
                    elif key==str(thetafcode):
                        variable,meta = _transformvar(lon[:],lat[:],theta,meta,
                                                      nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                        rdataset[meta[0]]= [variable,meta]
                        
            _logcollected(logfile,rdataset,meta,key)
          
    rdataset["lat"] = [np.array(lat),["lat","latitude","deg"] ]
    rdataset["lon"] = [np.array(lon),["lon","longitude","deg"]]
    rdataset["lev"] = [np.array(lev),["lev","sigma_coordinate","nondimensional"]       ]
    rdataset["levp"] = [np.array(levp),["levp","half_sigma_coordinate","nondimensional"]]
    rdataset["time"] = [np.array(time),["time","timestep_of_year","timesteps"]         ]      
    
    return rdataset


def advancedDataset(filename, variablecodes, mode='grid', substellarlon=180.0,
                    radius=1.0,gravity=9.80665,gascon=287.0,physfilter=False,logfile=None):
    '''Read a raw output file, and construct a dataset.
    
    Parameters
    ----------
    filename : str
        Path to the raw output file
    variablecodes : dict
        Variables to include. Each member must use the variable name as the key, and contain a sub-dict
        with the horizontal mode, zonal averaging, and physics filtering  options optionall set as 
        members. For example::
            {"ts":{"mode":"grid","zonal":False},
             "stf":{"mode":"grid","zonal":True,"physfilter":True}}
        Options that are not set take on their
        default values from :py:func:`dataset() <exoplasim.pyburn.dataset>`.
    mode : str, optional
        Horizontal output mode. Can be 'grid', meaning the Gaussian latitude-longitude grid used
        in ExoPlaSim, 'spectral', meaning spherical harmonics, 
        'fourier', meaning Fourier coefficients and latitudes, 'synchronous', meaning a
        Gaussian latitude-longitude grid in the synchronous coordinate system defined in
        Paradise, et al (2021), with the north pole centered on the substellar point, or
        'syncfourier', meaning Fourier coefficients computed along the dipolar meridians in the
        synchronous coordinate system (e.g. the substellar-antistellar-polar meridian, which is 0 degrees,
        or the substellar-evening-antistellar-morning equatorial meridian, which is 90 degrees). Because this
        will get assigned to the original latitude array, that will become -90 degrees for the polar
        meridian, and 0 degrees for the equatorial meridian, identical to the typical equatorial coordinate
        system.
    zonal : bool, optional
        For grid modes ("grid" and "synchronous"), compute and output zonal means
    physfilter : bool, optional
        Whether or not a physics filter should be used when transforming spectral variables to
        Fourier or grid domains
    substellarlon : float, optional
        If mode='synchronous', the longitude of the substellar point in equatorial coordinates,
        in degrees
    radius : float, optional
        Planet radius in Earth radii
    gravity : float, optional
        Surface gravity in m/s^2.
    gascon : float, optional
        Specific gas constant for dry gas (R$_d$) in J/kg/K. 
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
        
    Returns
    -------
    dict
        Dictionary of extracted variables
    '''
    
    plarad = radius*6371220.0 #convert Earth radii to metres
    
    rawdata = readfile(filename)
    
    
    lat = rawdata["lat"]
    lon = rawdata["lon"]
    lev = rawdata["lev"]
    time = rawdata["time"]
    
    nlat = len(lat)
    nlon = len(lon)
    nlev = len(lev)
    ntime = len(time)
    
    ntru = (nlon-1) // 3
    
    rdataset = {}
    
    windless=True #Once we get ua and va, this should be false
    
    rlat = lat*np.pi/180.0
    rlon = lon*np.pi/180.0
    colat = np.cos(rlat)
    
    #CODE 152 IS A PREREQUISITE OF THE READER, NOT OF A REQUEST, and the
    #difference is what this says out loud. Log surface pressure is read once
    #here, before any variable is looked at, and everything that follows
    #depends on it: the half- and full-level pressures, the surface pressure
    #the log reports, the horizontal gradients, and every derivation that uses
    #a pressure. So its absence is not "a variable could not be produced" --
    #the disposition `_logcollected` and `_DERIVATION_INPUTS` settle for that
    #-- it is a file this function cannot read at all, whatever was asked for.
    #It came back as a bare KeyError('152') from before the loop, which reads
    #as a request having gone wrong. world-k5db.
    if str(lnpscode) not in rawdata:
        raise Exception(
            "This file carries no code %s (log surface pressure) records. Every "
            "pressure level, every pressure field and every derivation that uses "
            "one is built from it before any requested variable is read, so it is "
            "a prerequisite of reading the file at all rather than a variable that "
            "could not be produced. Codes present: %s"
            %(lnpscode,", ".join(sorted((k for k in rawdata if k.isdigit()),key=int))))
    gridlnps,lnpsmeta = _transformvar(lon[:],lat[:],rawdata[str(lnpscode)][:],ilibrary[str(lnpscode)][:],nlat,nlon,
                                      nlev,ntru,ntime,mode='grid',substellarlon=substellarlon,
                                      physfilter=physfilter,zonal=False)
    dpsdx = np.zeros(gridlnps.shape)
    for jlat in range(nlat):
        dpsdx[...,jlat,:] = np.gradient(gridlnps[...,jlat,:],rlon*plarad*colat[jlat],axis=-1)
    dpsdy = np.gradient(gridlnps,rlat*plarad,axis=-2)
    gridps = np.exp(gridlnps)
    
    levp = np.zeros(nlev+1)
    levp[-1] = 1.0
    levp[1:-1] = 0.5*(lev[1:]+lev[0:-1])
    levp[0] = 0.5*lev[0]#-(levp[1]-lev[0])
    pa = gridps[:,np.newaxis,:,:] * lev[np.newaxis,:,np.newaxis,np.newaxis]
    hpa = gridps[:,np.newaxis,:,:] * levp[np.newaxis,:,np.newaxis,np.newaxis]
    
    meanpa = np.nanmean(pa,axis=(0,2,3))*1.0e-2
    meanhpa = np.nanmean(hpa,axis=(0,2,3))*1.0e-2
    
    _log(logfile,"Interface Pressure     Mid-Level Pressure")
    _log(logfile,"*****************************************") #%18s
    _log(logfile,"%14f hpa     ------------------"%(meanhpa[0]))
    for jlev in range(nlev):
        _log(logfile,"------------------     %14f hpa"%(meanpa[jlev]))
        _log(logfile,"%14f hpa     ------------------"%(meanhpa[jlev+1]))
    _log(logfile,"*****************************************") #%18s

    specmodes = np.zeros((ntru+1)*(ntru+2))
    
    w=0
    for m in range(ntru+1):
        for n in range(m,ntru+1):
            specmodes[w  ] = n
            specmodes[w+1] = n
            w+=2
    
    # THE POTENTIAL-TEMPERATURE DERIVATION IS SHARED ACROSS ITERATIONS OF THE
    # LOOP BELOW, and these two names are how. Deriving either level's theta
    # builds both, so whichever of codes 279 and 280 is asked for second reuses
    # the first's arrays instead of recomputing them.
    # They hold the RAW arrays and not the transformed ones on purpose:
    # `rdataset` carries the transformed copy, and handing that back to
    # `_transformvar` would transform it twice. Bound here rather than only in
    # the arm that fills them, so the dependence between iterations is stated
    # where a reader meets the loop, and so the reusing arm cannot be reached
    # with the names unbound whatever `rdataset` happens to contain.
    thetah = None
    theta  = None

    for request in variablecodes:
        '''Collect metadata from our built-in list, and extract 
        the variable data if it already exists; if not set a flag
        that we need to derive it.'''
        #ONE resolution for all three spellings of a request; `_resolvekey` says
        #why the branch on `type(key)` that used to be here was the defect.
        #After this line `key` is always the integer code as a string and
        #`meta[0]` is always the variable's name.
        #
        #THE OPTIONS ARE READ OFF THE CALLER'S OWN KEY, which is why `request`
        #survives the line below. `variablecodes` is the caller's dict and is
        #keyed however the caller spelled the request; the resolution used to
        #rebind `key` to the numeric code and then look the options up under
        #it, so the name-keyed request this function's own docstring shows --
        #{'ts':{...},'stf':{...}} -- raised KeyError '139'. world-hs5z.
        key,meta = _resolvekey(request)
        options = variablecodes[request]
        if key in rawdata:
            variable = rawdata[key][:]
            derived=False
        else:
            derived=True
        #_log(logfile,meta)
        meta.append(key)
        #_log(logfile,meta)
        #_log(logfile,meta,derived,rawdata.keys())
        if not derived:
            #_log(logfile,"Found variable; no need to derive: %s"%meta[0])
            mode = "grid"; zonal=False; physfilter=False
            if "mode" in options:
                mode=options["mode"]
            if "zonal" in options:
                zonal=options["zonal"]
            if "physfilter" in options:
                physfilter=options["physfilter"]
            variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
            rdataset[meta[0]]= [variable,meta]
            _logcollected(logfile,rdataset,meta,key)
        else: #derived=True       
        
            # Add in derived variables
            #_log(logfile,nlat,nlon,ntru,nlevs*ntimes)
            #ta = pyfft.sp2gp(np.asfortranarray(np.transpose(np.reshape(data["130"],(ntimes*nlevs,data["130"].shape[-1])))),
                             #nlat,nlon,ntru,int(physfilter))
            #ta = np.reshape(np.transpose(ta),(ntimes,nlevs,nlat,nlon))
            
            #data["ta"] = ta
            
            #An arm whose inputs are not in this raw is REPORTED and skipped;
            #`_DERIVATION_INPUTS` above has the table and the argument.
            missing = _missingderivationinputs(rawdata,key)
            if missing:
                _lognotderived(logfile,meta,key,missing)
                continue
            
            mode = "grid"; zonal=False; physfilter=False
            if "mode" in options:
                mode=options["mode"]
            if "zonal" in options:
                zonal=options["zonal"]
            if "physfilter" in options:
                physfilter=options["physfilter"]
            
            if key==str(ucode): #ua
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[key][:]
                    umeta.append(key)
                    vmeta = ilibrary[str(vcode)][:]
                    ua,va,meta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode=mode,substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=zonal,
                                                            radius=plarad)
                    windless = False
                else:
                    meta=umeta[:-1]
                    meta.append(key)
                    meta.append(umeta[-1])
                rdataset[meta[0]] = [ua,meta]
            elif key==str(vcode): #va
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[key][:]
                    vmeta.append(key)
                    ua,va,umeta,meta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode=mode,substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=zonal,
                                                            radius=plarad)
                    windless = False
                else:
                    meta=vmeta[:-1]
                    meta.append(key)
                    meta.append(vmeta[-1])
                rdataset[meta[0]] = [va,meta]
            elif key==str(spdcode): #spd
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[str(vcode)][:]
                    ua,va,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode=mode,substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=zonal,
                                                            radius=plarad)
                    windless = False
                meta = ilibrary[key][:]
                meta.append(key)
                meta.append(umeta[-1])
                spd = np.sqrt(ua**2+va**2)
                rdataset[meta[0]] = [spd,meta]
                
            elif key==str(dpsdxcode): #dpsdx
                meta = ilibrary[key][:]
                meta.append(key)
                variable = gridps*dpsdx
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(dpsdycode): #dpsdy
                meta = ilibrary[key][:]
                meta.append(key)
                variable = gridps*dpsdy
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(preccode): #precipiation
                # prc + prl
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["142"][:]+rawdata["143"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(ntopcode): #Net top radiation
                # rst + rlut
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["178"][:]+rawdata["179"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(nbotcode): #Net bottom radiation
                # rss + rls
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["176"][:]+rawdata["177"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(nheatcode): #Net heat flux
                # Melt*L*rho + rss + rls + hfss + hfls
                meta = ilibrary[key][:]
                meta.append(key)
                variable = (rawdata["218"][:]*L_TIMES_RHOH2O +rawdata["176"][:] + rawdata["177"][:]
                           +rawdata["146"][:] + rawdata["147"][:])
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(nh2ocode): #Net water flux
                # evap - mrro + precip
                meta = ilibrary[key][:]
                meta.append(key)
                variable = rawdata["182"][:] - rawdata["160"][:] + rawdata["142"][:] + rawdata["143"][:]
                variable,meta = _transformvar(lon[:],lat[:],variable,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(wcode): #Omega? vertical air velocity in Pa/s
                # w = p(j)*(u(i,j)*dpsdx(i,j)+v(i,j)*dpsdy(i,j)) 
                  #   - deltap(j)*(div(i,j)+u(i,j)*dpsdx(i,j)+v(i,j)*dpsdy(i,j))
                  
                
                #get pa
                #if "ps" in rdataset:
                    #ps,pmeta = _transformvar(lon[:],lat[:],rdataset["ps"][0][:],rdataset["ps"][1][:],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #else:
                    #ps,pmeta = _transformvar(lon[:],lat[:],gridps,ilibrary["134"],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #pa = ps[:,np.newaxis,:,:]*lev[np.newaxis,:,np.newaxis,np.newaxis]
                #We already got pa
                  
                if not windless:
                    uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta[:],vmeta[:],lat,
                                                            nlon,nlev,ntru,
                                                            ntime,mode='grid',radius=plarad,
                                                            substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=False)
                    dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                             mode='grid',substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                else:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[str(vcode)][:]
                    uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                            ntime,mode='grid',radius=plarad,
                                                            substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=False)
                    dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                             mode='grid',substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                    
                # VECTORISED 2026-08-18. This was a triple loop over (time, lat, lon) that
                # called np.append twice and cumulative_trapezoid once per GRID CELL --
                # 1.49e6 iterations for one T42 orbit, and np.append reallocates and copies
                # its whole result every call. Profiling one orbit put 246 s of 412 s in
                # np.append alone. The arithmetic below is identical, column by column; only
                # the integration is done on the level axis for the whole array at once.
                _gx = uu*dpsdx[:,np.newaxis,:,:] + vv*dpsdy[:,np.newaxis,:,:]
                _z0 = np.zeros((ntime,1,nlat,nlon))
                wap = pa*_gx - scipy.integrate.cumulative_trapezoid(
                            np.concatenate((_z0, dv+_gx), axis=1),
                            x=np.concatenate((_z0, pa), axis=1), axis=1)
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],wap,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                # NO CONVERSION. This divided by 100 to give hPa/s while the
                # entry for code 135 above declares `Pa s-1`, so the field was
                # a hundred times smaller than its own label said and than the
                # CF canonical unit for lagrangian_tendency_of_air_pressure.
                # Measured before the fix: an RMS of 2.6e-4 Pa/s where the run's
                # own divergence field implies 7e-2, correlating at 0.95 to 0.98
                # against omega rebuilt from continuity with a fitted scale of
                # 94. `ps` and `psl` are converted AND labelled hPa; this one
                # was converted and not labelled. world-w51.
                rdataset[meta[0]] = [variable,meta]
                
            elif key==str(wzcode): #Vertical wind wa
                # wa = -omega * gascon * ta / (grav * pa)
                
                #get pa
                #if "ps" in rdataset:
                    #ps,pmeta = _transformvar(lon[:],lat[:],rdataset["ps"][0][:],rdataset["ps"][1][:],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #else:
                    #ps,pmeta = _transformvar(lon[:],lat[:],gridps,ilibrary["134"],nlat,nlon,nlev,
                                             #ntru,ntime,mode='grid',substellarlon=substellarlon,
                                             #physfilter=physfilter,zonal=False)
                #pa = ps[:,np.newaxis,:,:]*lev[np.newaxis,:,np.newaxis,np.newaxis]
                #We already got pa
                
                if "wap" in rdataset:
                    omega = rdataset["wap"][0]
                else:
                    if not windless:
                        uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta[:],vmeta[:],
                                                                lat,nlon,nlev,ntru,
                                                                ntime,mode='grid',radius=plarad,
                                                                substellarlon=substellarlon,
                                                                physfilter=physfilter,zonal=False)
                        dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                                  mode='grid',substellarlon=substellarlon,
                                                  physfilter=physfilter,zonal=False)
                    else:
                        div  = rawdata[str(divcode)][:]
                        vort = rawdata[str(vortcode)][:]
                        umeta = ilibrary[str(ucode)][:]
                        vmeta = ilibrary[str(vcode)][:]
                        uu,vv,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,lat,nlon,nlev,ntru,
                                                                ntime,mode='grid',radius=plarad,
                                                                substellarlon=substellarlon,
                                                                physfilter=physfilter,zonal=False)
                        dv,dmeta = _transformvar(lon[:],lat[:],div,ilibrary[str(divcode)][:],nlat,nlon,nlev,ntru,ntime,
                                                  mode='grid',substellarlon=substellarlon,
                                                  physfilter=physfilter,zonal=False)
                        # VECTORISED 2026-08-18. This was a triple loop over (time, lat, lon) that
                        # called np.append twice and cumulative_trapezoid once per GRID CELL --
                        # 1.49e6 iterations for one T42 orbit, and np.append reallocates and copies
                        # its whole result every call. Profiling one orbit put 246 s of 412 s in
                        # np.append alone. The arithmetic below is identical, column by column; only
                        # the integration is done on the level axis for the whole array at once.
                        _gx = uu*dpsdx[:,np.newaxis,:,:] + vv*dpsdy[:,np.newaxis,:,:]
                        _z0 = np.zeros((ntime,1,nlat,nlon))
                        omega = pa*_gx - scipy.integrate.cumulative_trapezoid(
                                    np.concatenate((_z0, dv+_gx), axis=1),
                                    x=np.concatenate((_z0, pa), axis=1), axis=1)
                omega,wmeta = _transformvar(lon[:],lat[:],omega,vmeta,nlat,nlon,nlev,ntru,ntime,mode='grid',
                                            substellarlon=substellarlon,physfilter=physfilter)
                if "ta" in rdataset:
                    ta,tameta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode='grid',substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    ta,tameta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],
                                              nlat,nlon,nlev,ntru,ntime,mode='grid',
                                              substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                
                
                wa = -omega*gascon*ta / (gravity*pa)
                meta = ilibrary[key][:]
                meta.append(key)
                wa,meta = _transformvar(lon[:],lat[:],wa,meta,nlat,nlon,
                                        nlev,ntru,ntime,mode=mode,
                                        substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]] = [wa,meta]
                
            elif key==str(pscode): #surface pressure
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],gridps*1.0e-2,meta,nlat,nlon,
                                              nlev,ntru,ntime,
                                              mode=mode,substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(vpotcode): #Velocity potential (psi)
                meta = ilibrary[key][:]
                meta.append(key)
                vdiv,vmeta = _transformvar(lon[:],lat[:],rawdata[str(divcode)][:],
                                           meta,nlat,nlon,
                                           nlev,ntru,ntime,mode='spectral',substellarlon=substellarlon,
                                           physfilter=physfilter,zonal=False) #Need it to be spectral
                vdivshape = list(vdiv.shape[:-1])
                vdivshape[-1]*=2
                vdivshape = tuple(vdivshape)
                vdiv = np.reshape(vdiv,vdivshape)
                vpot = np.zeros(vdiv.shape)
                modes = np.resize(specmodes,vdiv.shape)
                vpot[...,2:] = vdiv[...,2:] * plarad**2/(modes**2+modes)[...,2:]

                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],vpot,meta,
                                              nlat,nlon,nlev,ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(stfcode): #Streamfunction (stf)
                if mode in ("fourier","spectral","syncfourier"):
                    if mode in ("fourier","spectral"):
                        tempmode = "grid"
                    else:
                        tempmode = "synchronous"
                else:
                    tempmode = mode
                if windless:
                    div  = rawdata[str(divcode)][:]
                    vort = rawdata[str(vortcode)][:]
                    umeta = ilibrary[str(ucode)][:]
                    vmeta = ilibrary[str(vcode)][:]
                    ua,va,umeta,vmeta = _transformvectorvar(lon[:],div,vort,umeta,vmeta,
                                                            lat,nlon,nlev,ntru,
                                                            ntime,mode=tempmode,
                                                            substellarlon=substellarlon,
                                                            physfilter=physfilter,zonal=False,
                                                            radius=plarad)
                    windless = False
                else:
                    ua,va,umeta2,vmeta2 = _transformvectorvar(lon[:],div,vort,umeta,vmeta,
                                                              lat,nlon,nlev,ntru,
                                                              ntime,mode=tempmode,
                                                              substellarlon=substellarlon,
                                                              physfilter=physfilter,zonal=False,
                                                              radius=plarad)
                                                              
                #svort,smeta = _transformvar(lon[:],lat[:],rawdata[str(vortcode)][:],
                                            #ilibrary[str(vortcode)][:],nlat,
                                            #nlon,nlev,ntru,ntime,mode='spectral',
                                            #substellarlon=substellarlon,physfilter=physfilter,
                                            #zonal=False) #Need it to be spectral
                #svortshape = list(svort.shape[:-1])
                #svortshape[-1]*=2
                #svortshape = tuple(svortshape)
                #svort = np.reshape(svort,svortshape)
                #stf = np.zeros(svort.shape)
                #modes = np.resize(specmodes,svort.shape)
                #stf[...,2:] = svort[...,2:] * plarad**2/(modes**2+modes)[...,2:]
                
                # VECTORISED 2026-08-18: same triple-loop pattern as the omega
                # branches above, integrated on the level axis instead.
                vadp = scipy.integrate.cumulative_trapezoid(va, x=pa, axis=1, initial=0.0)
                    
                prefactor = 2*np.pi*plarad*colat/gravity
                sign = 1 - 2*(tempmode=="synchronous") #-1 for synchronous, 1 for equatorial
                stf = sign*prefactor[np.newaxis,np.newaxis,:,np.newaxis]*vadp
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],stf,meta,nlat,nlon,nlev,ntru,ntime,mode=mode,
                                              substellarlon=substellarlon,physfilter=physfilter,
                                              zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(slpcode): #Sea-level pressure (slp)
                
                if "sg" in rdataset:
                    geopot,gmeta = _transformvar(lon[:],lat[:],rdataset["sg"][0][:],
                                                 ilibrary[str(geopotcode)][:],nlat,
                                                 nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                else:
                    geopot,gmeta = _transformvar(lon[:],lat[:],rawdata[str(geopotcode)][:],
                                                 ilibrary[str(geopotcode)][:],
                                                 nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                #temp should be bottom layer of atmospheric temperature
                
                if "ta" in rdataset:
                    tta,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    tta,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],nlat,
                                              nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                temp = tta[:,-1,...]
                
                #aph is half-level pressure
                #apf is full-level pressure
                aph = hpa[:,-1,...] #surface pressure
                apf =  pa[:,-1,...] #mid-layer pressure of bottom layer
                
                slp = np.zeros(geopot.shape)
                slp[abs(geopot)<1.0e-4] = aph[abs(geopot)<1.0e-4]
                
                mask = abs(geopot)>=1.0e-4
                alpha = gascon*RLAPSE_EARTH/gravity
                tstar = (1 + alpha*(aph[mask]/apf[mask]-1))*temp[mask]
                cold = tstar < PSL_COLD_GUARD_K_EARTH
                tstar[cold] = 0.5*(PSL_COLD_GUARD_K_EARTH+tstar[cold])
                tmsl = tstar + geopot[mask]*RLAPSE_EARTH/gravity
                ZPRT = geopot[mask] / (gascon*tstar)
                ZPRTAL = np.zeros(ZPRT.shape)
                mask2 = abs(tmsl-tstar)<1.0e-6
                mask3 = abs(tmsl-tstar)>=1.0e-6
                ZPRTAL[mask2] = 0.0
                alpha = gascon * (tmsl[mask3]-tstar[mask3])/geopot[mask][mask3]
                ZPRTAL[mask3] = ZPRT[mask3] * alpha
                slp[mask] = aph[mask] * np.exp(ZPRT*(1.0-ZPRTAL*(0.5-ZPRTAL/3.0)))
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],slp,meta,nlat,nlon,
                                              nlev,ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                                              
            elif key==str(geopotzcode): #Geopotential height 
                #we need temperature, humidity, half-level pressure
                if "hus" in rdataset:
                    qq,qmeta = _transformvar(lon[:],lat[:],rdataset["hus"][0][:],
                                             ilibrary[str(humcode)][:],nlat,nlon,
                                             nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                else:
                    qq,qmeta = _transformvar(lon[:],lat[:],rawdata[str(humcode)][:],ilibrary[str(humcode)][:],nlat,
                                             nlon,nlev,ntru,ntime,mode="grid",
                                             substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                qq[qq<0] = 0.0
                
                
                if "ta" in rdataset:
                    temp,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    temp,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],nlat,
                                               nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                if "sg" in rdataset:
                    oro,gmeta = _transformvar(lon[:],lat[:],rdataset["sg"][0][:],ilibrary[str(geopotcode)][:],nlat,
                                                 nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                else:
                    oro,gmeta = _transformvar(lon[:],lat[:],rawdata[str(geopotcode)][:],ilibrary[str(geopotcode)][:],
                                                 nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                gzshape = list(qq.shape)
                gzshape[1] = len(levp)
                gz = np.zeros(gzshape)
                
                gz[:,nlev,...] = oro[:] #bottom layer of geopotential Z is the orographic geopotential
                
                VTMP = RH2O/gascon - 1.0
                twolog2 = 2.0*np.log(2.0)
                
                if np.nanmax(qq)>=1.0e-14: #Non-dry atmosphere
                    for jlev in range(nlev-1,0,-1):
                        gz[:,jlev,...] = (gz[:,jlev+1,...]
                                        + gascon*temp[:,jlev,...]*(1.0+VTMP+qq[:,jlev,...])
                                                *np.log(hpa[:,jlev+1,...])/hpa[:,jlev,...])
                    gz[:,0,...] = gz[:,1,...] + gascon*temp[:,0,...]*(1.0+VTMP+qq[:,0,...])*twolog2
                    
                else: #Dry atmosphere
                    for jlev in range(nlev-1,0,-1):
                        gz[:,jlev,...] = (gz[:,jlev+1,...] + gascon*temp[:,jlev,...]
                                                             *np.log(hpa[:,jlev+1,...])/hpa[:,jlev,...])
                    gz[:,0,...] = gz[:,1,...] + gascon*temp[:,0,...]*twolog2
                
                gz *= 1.0/gravity
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],gz,meta,
                                              nlat,nlon,nlev,ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]

                
            elif key==str(rhumcode): #relative humidity (hur)
                
                if "ta" in rdataset:
                    temp,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,nlon,
                                              nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                              physfilter=physfilter,zonal=False)
                else:
                    temp,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],nlat,
                                               nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                
                if "hus" in rdataset:
                    qq,qmeta = _transformvar(lon[:],lat[:],rdataset["hus"][0][:],ilibrary[str(humcode)][:],nlat,nlon,
                                             nlev,ntru,ntime,mode="grid",substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                else:
                    qq,qmeta = _transformvar(lon[:],lat[:],rawdata[str(humcode)][:],ilibrary[str(humcode)][:],nlat,
                                             nlon,nlev,ntru,ntime,mode="grid",
                                             substellarlon=substellarlon,
                                             physfilter=physfilter,zonal=False)
                
                #ON THE MODEL'S OWN SATURATION BRANCH, ice below tmelt and liquid
                #at or above it, rather than on the liquid triple everywhere.
                #WORLD-HF12; the branch and its coefficients are in
                #`saturation_specific_humidity` above.
                zqsat  = saturation_specific_humidity(temp,pa,gascon)
                
                #A PERCENTAGE, and `ilibrary` says so. This is what the field
                #has always carried and what every consumer of it reads; what
                #was wrong is the units attribute, which declared `1`.
                rh     = qq/zqsat * 100.0
                
                rh[rh<0.0  ] =   0.0
                rh[rh>100.0] = 100.0
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],rh,meta,nlat,nlon,nlev,
                                              ntru,ntime,mode=mode,
                                    substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(hpresscode): #Half-level pressure
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],hpa,meta,nlat,nlon,
                                              nlev,ntru,ntime,mode=mode,
                                           substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(fpresscode): #Full-level pressure
                
                meta = ilibrary[key][:]
                meta.append(key)
                variable,meta = _transformvar(lon[:],lat[:],pa,meta,
                                              nlat,nlon,nlev,ntru,ntime,mode=mode,
                                          substellarlon=substellarlon,physfilter=physfilter,zonal=zonal)
                rdataset[meta[0]]= [variable,meta]
                
            elif key==str(thetahcode) or key==str(thetafcode): #Potential temperature
                
                if thetah is not None: #already derived on an earlier iteration
                    # ONE `meta` FOR BOTH ARMS, AND IT IS NOT INHERITED. The
                    # half-level arm used to build `meta` while the full-level
                    # arm did not, which reads as the full-level array being
                    # labelled with whatever the previous iteration left. It is
                    # not: the head of this loop reassigns `meta` from
                    # `ilibrary[key]` on every turn, so the arm that omitted it
                    # was already answering with the metadata of the key it was
                    # asked for. Verified for both codes in both orders and with
                    # an unrelated code between them, in `dataset` and in
                    # `advancedDataset`, which carry this block identically.
                    # Building it once here keeps the two arms symmetric so the
                    # question does not have to be answered again -- world-yzhs.
                    meta = ilibrary[key][:]
                    meta.append(key)
                    if key==str(thetahcode):
                        variable,meta = _transformvar(lon[:],lat[:],thetah,meta,nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                    elif key==str(thetafcode):
                        variable,meta = _transformvar(lon[:],lat[:],theta,meta,nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                    rdataset[meta[0]]= [variable,meta]
                else:
                    
                    if "ta" in rdataset:
                        ta,tmeta = _transformvar(lon[:],lat[:],rdataset["ta"][0][:],ilibrary[str(tempcode)][:],nlat,
                                                 nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,
                                                 physfilter=physfilter,zonal=False)
                    else:
                        ta,tmeta = _transformvar(lon[:],lat[:],rawdata[str(tempcode)][:],ilibrary[str(tempcode)][:],
                                                 nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                 substellarlon=substellarlon,physfilter=physfilter,
                                                 zonal=False)
                    
                    if "ts" in rdataset:
                        tsurf,tsmeta = _transformvar(lon[:],lat[:],rdataset["ts"][0][:],ilibrary[str(tscode)][:],nlat,
                                                     nlon,nlev,ntru,ntime,mode="grid",
                                                     substellarlon=substellarlon,
                                                     physfilter=physfilter,zonal=False)
                    else:
                        tsurf,tsmeta = _transformvar(lon[:],lat[:],rawdata[str(tscode)][:],ilibrary[str(tscode)][:],
                                                     nlat,nlon,nlev,ntru,ntime,mode="grid",
                                                     substellarlon=substellarlon,physfilter=physfilter,
                                                     zonal=False)
                    
                    thetah = np.zeros(hpa.shape)
                    theta  = np.zeros( pa.shape)
                    
                    kappa = 1.0/3.5
                    
                    for jlev in range(nlev-1):
                        thetah[:,jlev+1,...] = (0.5*(ta[:,jlev,...]+ta[:,jlev+1,...])
                                               *(gridps/hpa[:,jlev,...])**kappa)
                    thetah[:,nlev,...] = tsurf[:]
                    theta = 0.5*(thetah[:,:-1,...] + thetah[:,1:,...])
                    
                    meta = ilibrary[key][:]
                    meta.append(key)
                    if key==str(thetahcode):
                        variable,meta = _transformvar(lon[:],lat[:],thetah,meta,
                                                      nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                        rdataset[meta[0]]= [variable,meta]
                    elif key==str(thetafcode):
                        variable,meta = _transformvar(lon[:],lat[:],theta,meta,
                                                      nlat,nlon,nlev,ntru,
                                                      ntime,mode=mode,substellarlon=substellarlon,
                                                      physfilter=physfilter,zonal=zonal)
                        rdataset[meta[0]]= [variable,meta]
                        
            _logcollected(logfile,rdataset,meta,key)
          
    rdataset["lat"] = [np.array(lat),["lat","latitude","deg"] ]
    rdataset["lon"] = [np.array(lon),["lon","longitude","deg"]]
    rdataset["lev"] = [np.array(lev),["lev","sigma_coordinate","nondimensional"]       ]
    rdataset["levp"] = [np.array(levp),["levp","half_sigma_coordinate","nondimensional"]]
    rdataset["time"] = [np.array(time),["time","timestep_of_year","timesteps"]         ]      
    
    return rdataset

                
def netcdf(rdataset,filename="most_output.nc",append=False,logfile=None):
    '''Write a dataset to a netCDF file.
    
    Parameters
    ----------
    rdataset : dict
        A dictionary of outputs as generated from :py:func:`pyburn.dataset()<exoplasim.pyburn.dataset>`
    filename : str, optional
        Path to the output file that should be written.
    append : bool, optional
        Whether the file should be opened in "append" mode, or overwritten (default).
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
        
    Returns
    -------
    object
        A netCDF object corresponding to the file that has been written.
    '''
    import netCDF4 as nc
    
    latitude  = rdataset["lat" ]
    longitude = rdataset["lon" ]
    level     = rdataset["lev" ]
    levelp    = rdataset["levp"]
    timestamp = rdataset["time"]
    
    nlats  = len( latitude[0])
    nlons  = len(longitude[0])
    nlevs  = len(    level[0])
    ntimes = len(timestamp[0])
    ntru = (nlons-1)//3
    nmodes = ((ntru+1)*(ntru+2))//2
    
    complex64   = np.dtype([("real",np.float32),("imag",np.float32)]) 
    
    
    if append:
        ncd = nc.Dataset(filename, "a", format="NETCDF4")
        
        complex64_t = ncd.cmptypes["complex64"]
        
        ntimes0 = len(ncd.variables["time"][:])
        t0 = ntimes0
        t1 = t0+ntimes
        times = ncd.variables['time']
        times[t0:t1] = np.array(timestamp[0]).astype("float32")
    else:
        ncd = nc.Dataset(filename, "w", format="NETCDF4")
        
        complex64_t = ncd.createCompoundType(complex64,"complex64")
        
        t0 = 0
        t1 = ntimes
        
        lat = ncd.createDimension("lat",   nlats)
        lon = ncd.createDimension("lon",   nlons)
        lev = ncd.createDimension("lev",   nlevs)
        levp= ncd.createDimension("levp",  nlevs+1)
        ttime = ncd.createDimension("time",None)
        #cmplx = ncd.createDimension("complex",2)
        fourier = ncd.createDimension("fourier",nlons//2)
        sphmods = ncd.createDimension("modes",nmodes)
        
        latitudes   = ncd.createVariable("lat", "f4",("lat", ),zlib=True,least_significant_digit=6)
        longitudes  = ncd.createVariable("lon", "f4",("lon", ),zlib=True,least_significant_digit=6)
        levels      = ncd.createVariable("lev", "f4",("lev", ),zlib=True,least_significant_digit=6)
        hlevels     = ncd.createVariable("levp","f4",("levp",),zlib=True,least_significant_digit=6)
        times       = ncd.createVariable("time","f4",("time",),zlib=True,least_significant_digit=6)
        #complexn    = ncd.createVariable("complex",complex64_t,("complex",),
                                        #zlib=True,least_significant_digit=6)
        fourierc    = ncd.createVariable("fharmonic","f4",("fourier",),zlib=True,least_significant_digit=6)
        spharmonics = ncd.createVariable("modes","f4",("modes",),zlib=True,least_significant_digit=6)
    
        ncd.set_auto_mask(False)
        latitudes.set_auto_mask(False)  
        longitudes.set_auto_mask(False)   
        levels.set_auto_mask(False)  
        hlevels.set_auto_mask(False)
        times.set_auto_mask(False)
        #complexn.set_auto_mask(False)
        fourierc.set_auto_mask(False)
        spharmonics.set_auto_mask(False)
        
        latitudes.units  =  latitude[1][2]
        longitudes.units = longitude[1][2]
        levels.units     =     level[1][2]
        hlevels.units     =   levelp[1][2]
        times.units      = timestamp[1][2]
        #complexn.units   = "n/a"
        fourierc.units   = "n/a"
        spharmonics.units= "n/a"
        
        latitudes[:]   = np.array( latitude[0]).astype("float32")
        longitudes[:]  = np.array(longitude[0]).astype("float32")
        levels[:]      = np.array(    level[0]).astype("float32")
        hlevels[:]     = np.array(   levelp[0]).astype("float32")
        times[:]       = np.array(timestamp[0]).astype("float32")
        #complexn[0]["real"] = 1.0; complexn[0]["imag"] = 0.0
        #complexn[0]["real"] = 0.0; complexn[0]["imag"] = 1.0
        fourierc[:] = np.arange(nlons//2,dtype='float32')
        
        specmodes = np.zeros(nmodes)
        w=0
        for m in range(ntru+1):
            for n in range(m,ntru+1):
                specmodes[w  ] = n
                w+=1
        
        spharmonics[:] = np.array(specmodes).astype('float32')
        
        longitudes.axis = 'X'
        fourierc.axis   = 'X'
        spharmonics.axis    = 'X'
        latitudes.axis  = 'Y'
        levels.axis     = 'Z'
        hlevels.axis     = 'Z'
        
        latitudes.standard_name = latitude[1][1]
        longitudes.standard_name= longitude[1][1]
        levels.standard_name    = level[1][1]
        hlevels.standard_name    = levelp[1][1]
        #complexn.standard_name  = "complex_plane"
        fourierc.standard_name  = "fourier_coefficients"
        spharmonics.standard_name   = "spherical_real_modes"
        times.standard_name     = timestamp[1][1]
        
        latitudes.long_name = latitude[1][1]
        longitudes.long_name= longitude[1][1]
        levels.long_name    = "sigma at layer midpoints"
        hlevels.long_name   = "sigma at layer interfaces"
        #complexn.long_name  = "complex coefficients"
        fourierc.long_name  = "Fourier coefficients"
        spharmonics.long_name   = "Spherical harmonic real global modes"
        times.long_name     = timestamp[1][1]
        
        levels.positive  = "down"
        hlevels.positive = "down"
    
    keyvars = list(rdataset.keys())
    keyvars.remove("time")
    keyvars.remove("lat" )
    keyvars.remove("lon" )
    keyvars.remove("lev" )
    keyvars.remove("levp")
    
    for key in keyvars:
        datavar,meta = rdataset[key]
        try:
            dims = meta[4]
        except:
            _log(logfile,meta)
            raise
        shape = datavar.shape
        if "complex" in dims: #Complex dtype
            dims = dims[:-1]
            if not append:
                dvarmask = datavar[np.isfinite(datavar)]
                dvarmask = dvarmask[dvarmask!=0]
                if len(dvarmask)==0:
                    lsd = None
                else:
                    lsd = max(int(round(abs(np.log10(abs(dvarmask).min()))+0.5))+6,6) #get decimal place of smallest value
                    if abs(dvarmask).min()>=1.0:
                        lsd=6
                _log(logfile,"%s Decimal precision: "%key+str(lsd))
                try:
                    variable = ncd.createVariable(key,complex64_t,dims,zlib=True,
                                                  least_significant_digit=lsd)
                except:
                    _log(logfile,meta)
                    raise
                variable.set_auto_mask(False)
            else:
                variable = ncd.variables[key]
            data = np.empty(shape[:-1],complex64)
            data["real"] = datavar[...,0]; data["imag"] = datavar[...,1]
            variable[t0:t1,...] = data
        else:
            if not append:
                dvarmask = datavar[np.isfinite(datavar)]
                dvarmask = dvarmask[dvarmask!=0]
                if len(dvarmask)==0:
                    lsd = None
                else:
                    lsd = max(int(round(abs(np.log10(abs(dvarmask).min()))+0.5))+6,6) #get decimal place of smallest value
                    if abs(dvarmask).min()>=1.0:
                        lsd=6
                _log(logfile,"%s Decimal precision: "%key+str(lsd))
                try:
                    variable = ncd.createVariable(key,"f4",dims,zlib=True,least_significant_digit=lsd)
                except:
                    _log(logfile,meta)
                    raise
                variable.set_auto_mask(False)
                try:
                    variable[:] = datavar[:]
                except:
                    _log(logfile,dims,variable.shape,datavar.shape)
                    _log(logfile,meta)
                    raise
            else:
                variable = ncd.variables[key]
                variable[t0:t1,...] = datavar[:]
        if not append:
            variable.units = meta[2]
            variable.standard_name = meta[1]
            variable.long_name = meta[1]
            variable.units = meta[2]
            variable.code = meta[3]
            if key in FIELD_NOTES:
                variable.comment = FIELD_NOTES[key]
        if "fourier" not in dims and "modes" not in dims:
            variable.grid_type = "gaussian"
        _log(logfile,"Packing %8s in %s\t....... %d timestamps"%(key,filename,ntimes))
        
    ncd.sync()
    return ncd
    
def npsavez(rdataset,filename="most_output.npz",logfile=None):
    '''Write a dataset to a NumPy compressed .npz file.
    
    Two output files will be created: filename as specified (e.g. most_output.npz), which contains the
    data variables, and a metadata file (e.g. most_output_metadata.npz), which contains the metadata
    headers associated with each variable.
    
    Parameters
    ----------
    rdataset : dict
        A dictionary of outputs as generated from :py:func:`pyburn.dataset()<exoplasim.pyburn.dataset>`
    filename : str, optional
        Path to the output file that should be written.
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
        
    Returns
    -------
    tuple
        A 2-item tuple containing (variables, meta), each of which is a 
        dictionary with variable names as keys.
    '''
    variables = {}
    meta = {}
    variables["lat" ] = rdataset["lat" ][0]
    variables["lon" ] = rdataset["lon" ][0]
    variables["lev" ] = rdataset["lev" ][0]
    variables["levp"] = rdataset["levp"][0]
    variables["time"] = rdataset["time"][0]
    meta["lat" ] = rdataset["lat" ][1]
    meta["lon" ] = rdataset["lon" ][1]
    meta["lev" ] = rdataset["lev" ][1]
    meta["levp"] = rdataset["levp"][1]
    meta["time"] = rdataset["time"][1]
    keyvars = list(rdataset.keys())
    keyvars.remove("lat" )
    keyvars.remove('lon' ) 
    keyvars.remove("lev" )
    keyvars.remove("levp")
    keyvars.remove("time")
    for key in keyvars:
        variables[key] = rdataset[key][0].astype("float32")
        vmeta = rdataset[key][1]
        for n in range(len(vmeta)):
            if type(vmeta[n])==tuple or type(vmeta[n])==list:
                vmeta[n] = '/'.join(vmeta[n])
        meta[key] = rdataset[key][1]
        _log(logfile,"Packing %8s in %s\t....... %d timestamps"%(key,filename,rdataset[key][0].shape[0]))
    metafilename = filename[:-4]+"_metadata.npz"
    
    np.savez_compressed(metafilename,**meta)
    np.savez_compressed(filename,**variables)
    return (variables,meta)
    
def _writecsvs(filename,variables,meta,extension=None,logfile=None):
    '''Write CSV output files
    
    Files are placed in a subdirectory named from the filename naming pattern (stripping off the extension).
    
    Parameters
    ----------
    filename : str
        Filename pattern
    variables : dict
        Dictionary of variable data arrays
    meta : dict
        Dictionary of metadata fields for associated variables
    extension : str, optional
        File extension to use for individual files
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
        
    Returns
    -------
    list, str 
        List of paths to output files, and the containing directory.
    '''
    idx = filename[::-1].find(".")+1 #Index of last period separator (negative)
    dirname = filename[:-idx]
    if dirname[-4:]==".tar":
        dirname = dirname[:-4]
        idx+=4
    if extension is None:
        extension = filename[-idx:]
    fname = dirname
    if "/" in dirname:
        fname = dirname.split("/")[-1]
    os.system("mkdir %s"%dirname) #Create a subdirectory that just omits the file extension
    files = []
    dimvars = ["lat","lon","lev","levp","time"]
    keyvars = list(variables.keys())
    for var in dimvars:
        outname =  "%s/%s_%s%s"%(dirname,fname,var,extension)
        np.savetxt(outname,variables[var].astype("float32"),
                   header=(str(len(variables[var]))+",|||,"
                          +','.join(meta[var])),delimiter=',')
        keyvars.remove(var)
        files.append(outname)
    maxlen = 0
    for var in keyvars:
        maxlen = max(maxlen,len("%s/%s_%s%s"%(dirname,fname,var,extension)))
    maxlen+=1
    for var in keyvars:
        #This creates e.g. most_output/most_output_ts.csv if filename was most_output.csv
        shape = variables[var].shape
        dim2 = shape[-1]
        dim1 = int(np.prod(shape[:-1]))
        var2d = np.reshape(variables[var],(dim1,dim2)) #np.savetxt can only handle 2 dimensions
        outname =  "%s/%s_%s%s"%(dirname,fname,var,extension)
        try:
            np.savetxt(outname,var2d.astype("float32"),
                   header=(','.join(np.array(shape).astype(str))+",|||,"
                          +','.join(meta[var][:-1])+",".join(meta[var][-1])),delimiter=',')
        except:
            print(",".join(np.array(shape).astype(str)))
            print(",|||,")
            print(meta[var])
            print(','.join(meta[var]))
            print(','.join(np.array(shape).astype(str))+",|||,"
                          +','.join(meta[var]))
            raise
        #The original shape of the array to which it should be reshaped on unpacking is in the header,
        #with the actual metadata separated from the shape by '|||'
        files.append(outname)
        try:
            writeline = "Writing %8s to %"+str(maxlen)+"s\t....... %d timestamps"
            _log(logfile,writeline%(var,outname,variables[var].shape[0]))
        except:
            _log(logfile,"Writing %8s to %s"%(var,filename))
    return files,dirname+"/"
    
def csv(rdataset,filename="most_output.tar.gz",logfile=None,extracompression=False):
    r'''Write a dataset to CSV/TXT-type output, optionally compressed.
    
    If a tarball format (e.g. \*.tar or \*.tar.gz) is used, output files will be packed into a tarball.
    gzip (.gz), bzip2 (.bz2), and lzma (.xz) compression types are supported. If a tarball format is 
    not used, then accepted file extensions are .csv, .txt, or .gz. All three will produce a directory
    named following the filename pattern, with one file per variable in the directory. If the .gz extension
    is used, NumPy will compress each output file using gzip compression. 
    
    Files will only contain 2D
    variable information, so the first N-1 dimensions will be flattened. The original variable shape is
    included in the file header (prepended with a # character) as the first items in a comma-separated
    list, with the first non-dimension item given as the '|||' placeholder. On reading variables from these
    files, they should be reshaped according to these dimensions. This is true even in tarballs (which 
    contain CSV files).
    
    Parameters
    ----------
    rdataset : dict
        A dictionary of outputs as generated from :py:func:`pyburn.dataset()<exoplasim.pyburn.dataset>`
    filename : str, optional
        Path to the output file that should be written. This will be parsed to determine output type.
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
    extracompression : bool, optional
        If True, then component files in tarball outputs will be compressed individually with gzip, 
        instead of being plain-text CSV files.
        
    Returns
    -------
    tuple or str
        If non-tarball output was used, a tuple containing a list of paths to output files, and a string
        giving the name of the output directory. If tarball output was used, a relative path to the tarball.
    '''
    
    variables = {}
    meta = {}
    for key in rdataset:
        variables[key] = rdataset[key][0]
        meta[key] = rdataset[key][1]
    
    fileparts = filename.split('.')

    if fileparts[-2]=="tar": #We will be doing compression
        import tarfile
        ext = ".csv"
        if extracompression:
            ext = ".gz"
        files,dirname = _writecsvs(filename,variables,meta,extension=ext,logfile=logfile)
        namelen = len(filename)
        with tarfile.open(filename,"w:%s"%fileparts[-1]) as tarball:
            
            maxlen = 0
            for tfile in files:
                maxlen = max(maxlen,len(tfile))
            for var in files:
                varname = var
                if len(varname.split("/"))>2:
                    varname = "/".join(varname.split("/")[-2:])
                tarball.add(var,arcname=varname)
                writeline = "Packing %"+str(maxlen)+"s in %"+str(namelen)+"s"
                try:
                    _log(logfile,(writeline+" ....... %d timestamps")%(var,filename,
                                                                  rdataset[var][0].shape[0]))
                except:
                    _log(logfile,writeline%(var,filename))
        os.system("rm -rf %s"%dirname)
        return filename
        
    elif fileparts[-1]=="tar": #We're still making a tarball, but it won't be compressed
        import tarfile
        ext = ".csv"
        if extracompression:
            ext = ".gz"
        files,dirname = _writecsvs(filename,variables,meta,extension=ext,logfile=logfile)
        namelen = len(filename)
        
        with tarfile.open(filename,"w") as tarball:
            
            maxlen = 0
            for tfile in files:
                maxlen = max(maxlen,len(tfile))
            for var in files:
                tarball.add(var)
                writeline = "Packing %"+str(maxlen)+"s in %"+str(namelen)+"s"
                try:
                    _log(logfile,(writeline+"\t....... %d timestamps")%(var,filename,
                                                                  rdataset[var][0].shape[0]))
                except:
                    _log(logfile,writeline%(var,filename))
        os.system("rm -rf %s"%dirname)
        return filename
        
    else: #Just a collection of CSV/TXT-type files in a subdirectory, which may be individually-compressed.
        #These files can have .txt, .csv, or .gz file extensions.
        files,dirname = _writecsvs(filename,variables,meta,logfile=logfile)
        return files,dirname
     
def hdf5(rdataset,filename="most_output.hdf5",append=False,logfile=None):
    '''Write a dataset to HDF5 output.
    
    Note: HDF5 files are opened in append mode. This means that this format can be used to create
    a single output dataset for an entire simulation.
    
    HDF5 files here are generated with gzip compression at level 9, with chunk rearrangement and
    Fletcher32 checksum data protection.
    
    Parameters
    ----------
    rdataset : dict
        A dictionary of outputs as generated from :py:func:`pyburn.dataset()<exoplasim.pyburn.dataset>`
    filename : str, optional
        Path to the output file that should be written.
    append : bool, optional
        Whether or not the file should be opened in append mode, or overwritten (default). 
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
        
    Returns
    -------
    object
        An HDF5 object corresponding to the file that has been written.
    '''
    
    import h5py
    
    mode = "w"
    if append:
        mode = "a"
    hdfile = h5py.File(filename,mode)
    
    latitude  = rdataset["lat" ]
    longitude = rdataset["lon" ]
    level     = rdataset["lev" ]
    levelp    = rdataset["levp"]
    time      = rdataset["time"]
    
    keyvars = list(rdataset.keys())
    keyvars.remove("lat" )
    keyvars.remove("lon" )
    keyvars.remove("lev" )
    keyvars.remove("levp")
    keyvars.remove("time")
    
    #We only add lat, lon, and lev once to the file, so we do it here if the file appears to be new
    if "lat" not in hdfile:
        hdfile.create_dataset("lat",data=latitude[0].astype('float32'),compression='gzip',
                              compression_opts=9,shuffle=True,fletcher32=True)
        hdfile.attrs["lat"] = np.array(latitude[1]).astype('S') #Store metadata
    if "lon" not in hdfile:
        hdfile.create_dataset("lon",data=longitude[0].astype('float32'),compression='gzip',
                              compression_opts=9,shuffle=True,fletcher32=True)
        hdfile.attrs["lon"] = np.array(longitude[1]).astype('S') #Store metadata
    if "lev" not in hdfile:
        hdfile.create_dataset("lev",data=level[0].astype('float32'),compression='gzip',
                              compression_opts=9,shuffle=True,fletcher32=True)
        hdfile.attrs["lev"] = np.array(level[1]).astype('S') #Store metadata
    if "levp" not in hdfile:
        hdfile.create_dataset("levp",data=levelp[0].astype('float32'),compression='gzip',
                              compression_opts=9,shuffle=True,fletcher32=True)
        hdfile.attrs["levp"] = np.array(levelp[1]).astype('S') #Store metadata
    if "time" not in hdfile:
        hdfile.create_dataset("time",data=time[0].astype('float32'),compression='gzip',
                              maxshape=(len(time[0]),),compression_opts=9,
                              shuffle=True,fletcher32=True)
        hdfile.attrs["time"] = np.array(time[1]).astype('S') #Store metadata
    else:
        hdfile["time"].resize((hdfile["time"].shape[0]+len(time[0])),axis=0)
        hdfile["time"][-len(time[0]):] = time[0].astype("float32'")
        
    for var in keyvars:
        if var not in hdfile:
            maxshape = [None,]
            for dim in rdataset[var][0].shape[1:]:
                maxshape.append(dim)
            maxshape=tuple(maxshape)
            hdfile.create_dataset(var,data=rdataset[var][0].astype("float32"),compression="gzip",
                                  maxshape=maxshape,compression_opts=9,shuffle=True,fletcher32=True)
            #_log(logfile,rdataset[var][1])
            #_log(logfile,np.array(rdataset[var][1]).astype('S'))
            meta = rdataset[var][1]
            meta[-1] = ','.join(meta[-1])
            try:
                hdfile.attrs[var] = np.array(meta).astype('S') #Store metadata
            except:
                _log(logfile,meta)
        else:
            hdfile[var].resize((hdfile[var].shape[0]+rdataset[var][0].shape[0]),axis=0) #Expand file
            hdfile[var][-rdataset[var][0].shape[0]:] = rdataset[var][0].astype("float32") #Append
        _log(logfile,"Packing %8s in %s\t....... %d timestamps"%(var,filename,rdataset[var][0].shape[0]))
    return hdfile
             

def postprocess(rawfile,outfile,logfile=None,namelist=None,variables=None,mode='grid',
                zonal=False, substellarlon=180.0, physfilter=False,timeaverage=True,stdev=False,
                times=12,interpolatetimes=True,radius=1.0,gravity=9.80665,gascon=287.0,mars=False):
    r'''Convert a raw output file into a postprocessed formatted file.
    
    Output format is determined by the file extension of outfile. Current supported formats are 
    NetCDF (\*.nc), HDF5 (\*.hdf5, \*.he5, \*.h5), numpy's ``np.savez_compressed`` format (\*.npz), and CSV format. If NumPy's 
    single-array .npy extension is used, .npz will be substituted--this is a compressed ZIP archive 
    containing .npy files. Additionally, the CSV output format can be used in compressed form either
    individually by using the .gz file extension, or collectively via tarballs (compressed or uncompressed).
    
    If a tarball format (e.g. \*.tar or \*.tar.gz) is used, output files will be packed into a tarball.
    gzip (.gz), bzip2 (.bz2), and lzma (.xz) compression types are supported. If a tarball format is 
    not used, then accepted file extensions are .csv, .txt, or .gz. All three will produce a directory
    named following the filename pattern, with one file per variable in the directory. If the .gz extension
    is used, NumPy will compress each output file using gzip compression. 
    
    CSV-type files will only contain 2D
    variable information, so the first N-1 dimensions will be flattened. The original variable shape is
    included in the file header (prepended with a # character) as the first items in a comma-separated
    list, with the first non-dimension item given as the '|||' placeholder. On reading variables from these
    files, they should be reshaped according to these dimensions. This is true even in tarballs (which 
    contain CSV files).
    
    A T21 model output with 10 vertical levels, 12 output times, all supported variables in grid 
    mode,and no standard deviation computation will have the following sizes for each format:
    
        +----------------+-----------+
        |Format          | Size      |
        +================+===========+
        |netCDF          | 12.8 MiB  |
        +----------------+-----------+
        |HDF5            | 17.2 MiB  |
        +----------------+-----------+
        |NumPy (default) | 19.3 MiB  |
        +----------------+-----------+
        |tar.xz          | 33.6 MiB  |
        +----------------+-----------+
        |tar.bz2         | 36.8 MiB  |
        +----------------+-----------+
        |gzipped         | 45.9 MiB  |
        +----------------+-----------+
        |uncompressed    | 160.2 MiB |
        +----------------+-----------+
            
    Using the NetCDF (.nc) format requires the netCDF4 python package.
    
    Using the HDF5 format (.h5, .hdf5, .he5) requires the h5py python package.
    
    Parameters
    ----------
    rawfile : str
        Path to the raw output file
    outfile : str
        Path to the destination output file. The file extension determines the format. Currently,
        netCDF (\*.nc). numpy compressed (\*.npz), HDF5 (\*.hdf5, \*.he5, \*.h5), or CSV-type (\*.csv, \*.txt, \*.gz, \*.tar, \*.tar.gz,
        \*.tar.bz2, \*.tar.xz) are supported. If a format (such as npz) that requires
        that metadata be placed in a separate file is chosen, a second file with a '_metadata' suffix will be
        created.
    append : bool, optional
        If True, and outfile already exists, then append to outfile rather than overwriting it. Currently
        only supported for netCDF and HDF5 formats. Support for other formats coming soon.
    logfile : str or None, optional
        If None, log diagnostics will get printed to standard output. Otherwise, the log file
        to which diagnostic output should be written.
    namelist : str, optional
        Path to a burn7 postprocessor namelist file. If not given, then ``variables`` must be set. 
    variables : list or dict, optional
        If a list is given, a list of either variable keycodes (integers or strings), or the abbreviated
        variable name (e.g. 'ts' for surface temperature). If a dict is given, each item in the dictionary
        should have the keycode or variable name as the key, and the desired horizontal mode and additional
        options for that variable as a sub-dict. Each member of the subdict should be passable as **kwargs 
        to :py:func:`advancedDataset() <exoplasim.pyburn.advancedDataset>`. If None, then ``namelist`` must be set.
    mode : str, optional
        Horizontal output mode, if modes are not specified for individual variables. Options are 
        'grid', meaning the Gaussian latitude-longitude grid used
        in ExoPlaSim, 'spectral', meaning spherical harmonics, 
        'fourier', meaning Fourier coefficients and latitudes, 'synchronous', meaning a
        Gaussian latitude-longitude grid in the synchronous coordinate system defined in
        Paradise, et al (2021), with the north pole centered on the substellar point, or
        'syncfourier', meaning Fourier coefficients computed along the dipolar meridians in the
        synchronous coordinate system (e.g. the substellar-antistellar-polar meridian, which is 0 degrees,
        or the substellar-evening-antistellar-morning equatorial meridian, which is 90 degrees). Because this
        will get assigned to the original latitude array, that will become -90 degrees for the polar
        meridian, and 0 degrees for the equatorial meridian, identical to the typical equatorial coordinate
        system.
    zonal : bool, optional
        Whether zonal means should be computed for applicable variables.
    substellarlon : float, optional
        Longitude of the substellar point. Only relevant if a synchronous coordinate output mode is chosen.
    physfilter : bool, optional
        Whether or not a physics filter should be used in spectral transforms.
    times : int or array-like or None, optional
        Either the number of timestamps by which to divide the output, or a list of times given as a fraction
        of the output file duration (which enables e.g. a higher frequency of outputs during periapse of an
        eccentric orbit, when insolation is changing more rapidly). If None, the timestamps in the raw output will be written directly to file.
    timeaverage : bool, optional
        Whether or not timestamps in the output file should be averaged to produce the requested number of 
        output timestamps. Timestamps for averaged outputs will correspond to the middle of the averaged time period.
    stdev : bool, optional
        Whether or not standard deviations should be computed. If timeaverage is True, this will be the 
        standard deviation over the averaged time period; if False, then it will be the standard deviation
        over the whole duration of the output file
    interpolatetimes : bool, optional
        If true, then if the times requested don't correspond to existing timestamps, outputs will be
        linearly interpolated to those times. If false, then nearest-neighbor interpolation will be used.
    radius : float, optional
        Planet radius in Earth radii
    gravity : float, optional
        Surface gravity in m/s^2.
    gascon : float, optional
        Specific gas constant for dry gas (R$_d$) in J/kg/K.  
    mars : bool, optional
        If True, use Mars constants
    
    '''
    #Check output format legality
    
    fileparts = outfile.split('.')
    if fileparts[-1] == "nc":
        pass #OK
    elif fileparts[-1] == "npz" or fileparts[-1] == "npy":
        pass #OK
    elif (fileparts[-1] in ("csv","txt","gz","tar") or \
          (fileparts[-2]+"."+fileparts[-1]) in ("tar.gz","tar.bz2","tar.xz")):
        pass #OK
    elif fileparts[-1] in ("hdf5","h5","he5"):
        pass #OK
    else:
        raise Exception("Unsupported output format detected. Supported formats are:\n\t\n\t%s"%("\n\t".join(SUPPORTED)))
    
    _log(logfile,"==================================")
    _log(logfile,"| PYBURN EXOPLASIM POSTPROCESSOR |")
    _log(logfile,"|  v1.0, Adiv Paradise (C) 2021  |")
    _log(logfile,"==================================")
    _log(logfile,"\n")
    _log(logfile,("--------" +"-"*len(rawfile) + "----"))
    _log(logfile,("Reading %"+"%d"%len(rawfile)+"s ...")%rawfile)
    _log(logfile,("--------" +"-"*len(rawfile) + "----"))
    _log(logfile,"\n")
    
    if namelist is None:
        if variables is None:
            variables = list(ilibrary.keys())
        if mars:
            radius = MARS_RADIUS/6371220.0
            gascon = MARS_RD
            gravity = MARS_GRAV
        if type(variables)==tuple or type(variables)==list:
            data = dataset(rawfile, variables, mode=mode,radius=radius,gravity=gravity,gascon=gascon, 
                           zonal=zonal, substellarlon=substellarlon, 
                           physfilter=physfilter,logfile=logfile)
        elif type(variables)==dict: #for advancedDataset
            data = advancedDataset(rawfile, variables, mode=mode,radius=radius,gravity=gravity,
                                   gascon=gascon, zonal=zonal, substellarlon=substellarlon, 
                                   physfilter=physfilter, logfile=logfile)
        
    else:
        #Scrape namelist
        variables=None
        with open(namelist,"r") as fname:
            fnamelist = fname.read().split('\n')
        for line in fnamelist:
            parts = line.split('=')
            if len(parts)>1:
                key = parts[0]
                arg = parts[1]
                if key=="code" or key=="CODE":
                    variables = arg.split(',')
                elif key=="htype" or key=="HYTPE":
                    if arg=="g" or arg=="G":
                        mode="grid"
                    elif arg=="z" or arg=="Z":
                        mode="grid"
                        zonal=True
                    elif arg=="s" or arg=="S":
                        mode="spectral"
                    elif arg=="f" or arg=="F":
                        mode="fourier"
                elif key=="mean" or key=="MEAN":
                    if int(arg)==0:
                        timeaverage=False
                        stdev = False
                    elif int(arg)==1:
                        timeaverage=True
                        stdev = False
                    elif int(arg)==2:
                        stdev = True
                    elif int(arg)==3:
                        timeaverage=True
                        stdev = True
                elif key=="radius" or key=="RADIUS":
                    radius = float(arg)/6371220.0      #Radii in the namelist are given in metres
                elif key=="gravity" or key=="GRAVITY":
                    gravity = float(arg)
                elif (key=="mars" or key=="MARS") and int(arg)==1:
                    gravity = MARS_GRAV
                    radius  = MARS_RADIUS/6371220.0    #We want to start off with radii in Earth radii
                    gascon  = MARS_RD      #This is called RD in burn7, not gascon
        data = dataset(rawfile, variables, mode=mode,radius=radius,gravity=gravity,gascon=gascon, 
                       zonal=zonal, substellarlon=substellarlon, physfilter=physfilter,logfile=logfile)
        
    # Compute time averages, binning, stdev, etc
    
    dtimes = data["time"][0]
    ntimes = len(dtimes)
    
    if times is None:
        times = ntimes
    
    if type(times)==int: #A number of time outputs was specified
        times = max(times,1)
        if ntimes==times: #The number of outputs exactly equals the number provided
            timeaverage = False #This way stdev still gets computed, but over the whole file.
        
        else:
            if timeaverage:
               _log(logfile,"\nComputing averages, going from %d timestamps to %d ..."%(ntimes,times))
               if times>ntimes and interpolatetimes:
                   _log(logfile,
                        "Interpolating by a factor of 10 to compute averages at super-resolution....")
                   ttimes = np.linspace(dtimes[0],dtimes[-1],num=10*ntimes)
                   indices = np.digitize(np.linspace(dtimes[0],dtimes[-1],num=times+1),ttimes)-1
                   indices[-1] = len(ttimes)
                   counts = np.diff(indices)
                   newtimes = np.linspace(dtimes[0],dtimes[-1],num=times+1)
                   newtimes = 0.5*(newtimes[:-1]+newtimes[1:])
                   varkeys = list(data.keys())
                   varkeys.remove("time")
                   varkeys.remove("lat")
                   varkeys.remove("lon")
                   varkeys.remove("lev")
                   varkeys.remove("levp")
                   if stdev:
                       _log(logfile,"Computing standard deviations ....")
                   for var in varkeys:
                        odata = data[var][0][:]
                        interpfunc = scipy.interpolate.interp1d(dtimes,odata,axis=0,kind='linear')
                        tempdata = interpfunc(ttimes)
                        newshape = list(odata.shape)
                        newshape[0] = times
                        newshape = tuple(newshape)
                        newcounts = np.transpose(np.resize(counts,newshape[::-1]))
                        data[var][0] = np.add.reduceat(tempdata,indices[:-1],axis=0)/ newcounts
                        if stdev:  #Compute standard deviation
                            stdvar = np.zeros(data[var][0].shape)
                            for nt in range(stdvar.shape[0]):
                                stdvar[nt,...] = np.std(tempdata[indices[nt]:indices[nt+1]],axis=0)
                            stdmeta = list(data[var][1][:])
                            stdmeta[0]+="_std"
                            stdmeta[1]+="_standard_deviation"
                            data[var+"_std"] = (stdvar,stdmeta)
               else:
                   indices = np.linspace(0,ntimes,times+1,True).astype(int)
                   counts = np.diff(indices)
                   varkeys = list(data.keys())
                   varkeys.remove("time")
                   varkeys.remove("lat")
                   varkeys.remove("lon")
                   varkeys.remove("lev")
                   varkeys.remove("levp")
                   newtimes = np.add.reduceat(dtimes,indices[:-1]) / counts
                   if stdev:
                       _log(logfile,"Computing standard deviations ....")
                   for var in varkeys:
                       odata = data[var][0][:]
                       newshape = list(odata.shape)
                       newshape[0] = times
                       newshape = tuple(newshape)
                       newcounts = np.transpose(np.resize(counts,newshape[::-1]))
                       data[var][0] = np.add.reduceat(odata,indices[:-1],axis=0) / newcounts
                       if stdev:  #Compute standard deviation
                           stdvar = np.zeros(data[var][0].shape)
                           for nt in range(stdvar.shape[0]):
                               stdvar[nt,...] = np.std(odata[indices[nt]:indices[nt+1]],axis=0)
                           stdmeta = list(data[var][1][:])
                           stdmeta[0]+="_std"
                           stdmeta[1]+="_standard_deviation"
                           data[var+"_std"] = (stdvar,stdmeta)
               data["time"][0] = newtimes
            else:
               if interpolatetimes:
                   interpolation = "linear"
                   _log(logfile,"\nInterpolating from %d timestamps to %d ..."%(ntimes,times))
               else:
                   interpolation = "nearest"
                   _log(logfile,"\nSelecting %d timestamps from %d ..."%(times,ntimes))
               newtimes = np.linspace(dtimes[0],dtimes[-1],num=times) #We can't extrapolate; only interpolate
               varkeys = list(data.keys())
               varkeys.remove("time")
               varkeys.remove("lat")
               varkeys.remove("lon")
               varkeys.remove("lev")
               varkeys.remove("levp")
               for var in varkeys:
                   odata = data[var][0][:]
                   interpfunc = scipy.interpolate.interp1d(dtimes,odata,axis=0,kind=interpolation)
                   data[var][0] = interpfunc(newtimes)
               if not interpolatetimes:
                   interpfunc = scipy.interpolate.interp1d(dtimes,dtimes,kind="nearest")
                   data["time"][0] = interpfunc(newtimes)
               else:
                   data["time"][0] = newtimes
                   
    else: #A list of times was specified
        
        if timeaverage: #times values are assumed to be bin edges
            _log(logfile,"\nComputing averages, going from %d timestamps to %d ..."%(ntimes,len(times)-1))
            if not interpolatetimes: #We will always round down to the nearest neighbor
                _log(logfile,
                     "Interpolation disabled, so bin edges are being selected via nearest-neighbor.")
                indices = np.digitize(np.array(times)*(dtimes[-1]-dtimes[0])+dtimes[0],dtimes)-1
                counts = np.diff(indices)
                varkeys = list(data.keys())
                varkeys.remove("time")
                varkeys.remove("lat")
                varkeys.remove("lon")
                varkeys.remove("lev")
                varkeys.remove("levp")
                newtimes = np.add.reduceat(dtimes,indices[:-1]) / counts
                if stdev:
                    _log(logfile,"Computing standard deviations ....")
                for var in varkeys:
                    odata = data[var][0][:]
                    newshape = list(odata.shape)
                    newshape[0] = len(times)-1
                    newshape = tuple(newshape)
                    newcounts = np.transpose(np.resize(counts,newshape[::-1]))
                    data[var][0] = np.add.reduceat(odata,indices[:-1],axis=0) / newcounts
                    if stdev:  #Compute standard deviation
                        stdvar = np.zeros(data[var][0].shape)
                        for nt in range(stdvar.shape[0]):
                            stdvar[nt,...] = np.std(odata[indices[nt]:indices[nt+1]],axis=0)
                        stdmeta = list(data[var][1][:])
                        stdmeta[0]+="_std"
                        stdmeta[1]+="_standard_deviation"
                        data[var+"_std"] = (stdvar,stdmeta)
                data["time"][0] = newtimes
            else: #First we'll interpolate to high time resolution, then compute average via binning
                _log(logfile,"Interpolating to find bin edges....")
                ttimes = np.linspace(dtimes[0],dtimes[-1],num=10*ntimes)
                indices = np.digitize(np.array(times)*(dtimes[-1]-dtimes[0])+dtimes[0],ttimes)-1
                counts = np.diff(indices)
                varkeys = list(data.keys())
                varkeys.remove("time")
                varkeys.remove("lat")
                varkeys.remove("lon")
                varkeys.remove("lev")
                varkeys.remove("levp")
                if stdev:
                    _log(logfile,"Computing standard deviations ....")
                for var in varkeys:
                    odata = data[var][0][:]
                    interpfunc = scipy.interpolate.interp1d(dtimes,odata,axis=0,kind='linear')
                    tempdata = interpfunc(ttimes)
                    newshape = list(odata.shape)
                    newshape[0] = len(times)-1
                    newshape = tuple(newshape)
                    newcounts = np.transpose(np.resize(counts,newshape[::-1]))
                    data[var][0] = np.add.reduceat(tempdata,indices[:-1],axis=0)/ newcounts
                    if stdev:  #Compute standard deviation
                        stdvar = np.zeros(data[var][0].shape)
                        for nt in range(stdvar.shape[0]):
                            stdvar[nt,...] = np.std(tempdata[indices[nt]:indices[nt+1]],axis=0)
                        stdmeta = list(data[var][1][:])
                        stdmeta[0]+="_std"
                        stdmeta[1]+="_standard_deviation"
                        data[var+"_std"] = (stdvar,stdmeta)
                newtimes = np.array(times)
                newtimes = 0.5*(newtimes[:-1]+newtimes[1:])*dtimes[-1]
                data["time"][0] = newtimes
                    
        else:
            newtimes = np.array(times)*(dtimes[-1]-dtimes[0])+dtimes[0] #Convert to timestamps
            if interpolatetimes:
                interpolation = "linear"
                _log(logfile,"\nInterpolating from %d timestamps to %d ..."%(ntimes,len(times)))
            else:
                interpolation = "nearest"
                _log(logfile,"\nSelecting %d timestamps from %d ..."%(len(times),ntimes))
            varkeys = list(data.keys())
            varkeys.remove("time")
            varkeys.remove("lat")
            varkeys.remove("lon")
            varkeys.remove("lev")
            varkeys.remove("levp")
            for var in varkeys:
                odata = data[var][0][:]
                interpfunc = scipy.interpolate.interp1d(dtimes,odata,axis=0,kind=interpolation)
                data[var][0] = interpfunc(newtimes)
            if not interpolatetimes:
                interpfunc = scipy.interpolate.interp1d(dtimes,dtimes,kind="nearest")
                data["time"][0] = interpfunc(newtimes)
            else:
                data["time"][0] = newtimes
        
    #Standard deviation if timeaverage is False
    if not timeaverage and stdev:
        _log(logfile,"\nComputing standard deviations ....")
        for var in varkeys:
            stdvar = np.std(data[var],axis=0)
            stdmeta = list(data[var][1][:])
            stdmeta[0]+="_std"
            stdmeta[1]+="_standard_deviation"
            data[var+"_std"] = (stdvar,stdmeta)
    
        
    # Write to output
    
    _log(logfile,"\n")
    _log(logfile,("--------" +"-"*len(outfile) + "----"))
    _log(logfile,("Writing %"+"%d"%len(outfile)+"s ...")%outfile)
    _log(logfile,("--------" +"-"*len(outfile) + "----"))
    _log(logfile,"\n")
    
    fileparts = outfile.split('.')
    if fileparts[-1] == "nc":
        output=netcdf(data,filename=outfile,logfile=logfile)
        output.close()
    elif fileparts[-1] == "npz" or fileparts[-1] == "npy":
        output=npsavez(data,filename=outfile,logfile=logfile)
    elif (fileparts[-1] in ("csv","txt","gz","tar") or \
          (fileparts[-2]+"."+fileparts[-1]) in ("tar.gz","tar.bz2","tar.xz")):
        output=csv(data,filename=outfile,logfile=logfile)
    elif fileparts[-1] in ("hdf5","h5","he5"):
        output=hdf5(data,filename=outfile,logfile=logfile)
        output.close()
    else:
        raise Exception("Unsupported output format detected. Supported formats are:\n\t\n\t%s"%("\n\t".join(SUPPORTED)))
    
    _log(logfile,"\n")
    _log(logfile,"%s closed."%outfile)
    _log(logfile,"\n")
    
    _log(logfile,"================================")
    _log(logfile,"| PYBURN FINISHED SUCCESSFULLY |")
    _log(logfile,"================================")