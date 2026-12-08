################################################################################
# INPUT_PARAMETERS.jl
# DESCRIPTION: Controls key variables that set up the model, usually modified at 
# each run by the user. Planet to model, logging notes, filenames, whether it's 
# a seasonal cycle or equilibrium run, which atmospheric parameter to vary, 
# solar input, water parameters, species modeled, algorithm tolerances, and stuff
# to control which species densities are updated due to chemistry or transport.
# 
# Eryn Cangi
# Created April 2024
# Last edited: August 2024
# Currently tested for Julia: 1.8.5
################################################################################

# Set the planet 
# =======================================================================================================
const planet = "Venus"
    # OPTIONS: "Mars", "Venus"

# Input and output files, directory
# =======================================================================================================
const rhapscase = 2 # Change each time
const results_dir = "/home/emc/Insync/OneDrive-CU/Research/Photochemistry/Results_$(planet)/RHAPS/Case$(rhapscase)/" # NewAtmDensity/"#  For making a new atmosphere: NewAtmDensity/
const initial_atm_file = "/home/emc/GITREPOS/bluejay/$(planet)-Inputs/INITIAL_GUESS_VENUS_RHAPS_v2.h5"
    # Folder for making a new atmosphere: code_dir*"../Results_$(planet)/RHAPS/NewAtmDensity/StartingFiles/atmv0.5_allin.h5"# 
    # normal: "$(planet)-Inputs/INITIAL_GUESS_VENUS_RHAPS_v2.h5" 
    # ---- CONVERGING A NEW ATMOSPHERE FROM SCRATCH ----
    # Recommended to use the following file names and store in finishedatms/:
    # 1. atmv0.1_co2.h5: a CO2-only atmosphere converged with diffusion on and no chemistry.
    # 2. atmv0.2_neutrals.h5: Neutrals that don't include nitrogen, and N2, but no other nitrogen neutrals. Converged "neutrals" with chemistry and diffusion.
    # 3. atmv0.3_ions.h5: atmosphere with the basic ionosphere added in. converged "ions" with chemistry. 
    # 4. atmv0.4_mostions.h5: more ions added in plus nitrogen neutrals
    # 5. atmv0.5_allspc.h5: everything all together
    # 
    # OPTIONS: 
    # --------- Mars ----------
    # INITIAL_GUESS_MARS.h5 --> Basic Mars starting file.
    # INITIAL_GUESS_MARS_bxz4YnHk.h5 --> A Mars atmosphere that includes N2O, NO2, and their ions;
    #                                    not particularly motivated by any present-day data.    
    # --------- Venus ----------                                     
    # INITIAL_GUESS_VENUS_vGFd5b0a.h5 --> Best Venus initial atmosphere 
    # INITIAL_GUESS_VENUS_oUT0ZbGN.h5 --> Venus initial atmosphere with basic chlorine and sulfur species included.
    # INITIAL_GUESS_VENUS_RHAPS_v2.h5 --> Initial atmosphere using Kevin France's spectrum for Case 1 (Venus around the Sun) and the proper lower boundary condition of ntot=1.74e15.
    # INITIAL_GUESS_VENUS_RHAPS_case1_converged.h5 --> Happy Case 1 with good spectrum, good boundary conditions.
    # INITIAL_GUESS_VENUS_RHAPS_case2_converged.h5 --> Happy Case 2 with good spectrum, good boundary conditions, temps from PlanetITTR.
    # INITIAL_GUESS_VENUS_RHAPS_case3_converged.h5 --> Happy Case 3 with good spectrum, good boundary conditions.
const final_atm_file = "final_atmosphere.h5"
const reaction_network_spreadsheet = code_dir*"$(planet)-Inputs/REACTION_NETWORK_$(uppercase(planet)).xlsx"
    # OPTIONS: "REACTION_NETWORK_MIN_IONOSPHERE.xlsx", code_dir*"REACTION_NETWORK_$(uppercase(planet)).xlsx"

# Descriptive attributes of this model run
# =======================================================================================================
const short_summary = "case$(rhapscase)_PlanetITTRtemps" 
      # a short string that will be added to the results folder, to jog your memory of what you did.
      # Recommended not to include spaces. May be blank.
const logged_long_description = "RHAPS Case $(rhapscase): Increase upper boundary to 5000 km" 
      # Brief summary of simulation goal, will be in the log file but not the results folder name.
const results_version = "v0.4"  
      # Helps keep track of attempts if you need to keep changing things. Will be appended to results
      # folder name.

# Set the modifiable atmospheric parameters
# =======================================================================================================
const seasonal_cycle = false  # Whether to simulate one season or run to equilibrium.
    # OPTIONS: 
    # true (short, one season)
    # false (run to equilibrium)
const exp_type = "temperature" # Goes into the filename and log to show which parameter was varied.
    # OPTIONS: 
    # temperature: varying the exobase temperature
    # water: varying the amount of water in the mesosphere 
    # insolation: varying insolation due to either solar cycle or orbital distance
    # all: all three are modified; use only with special_seasonal_case != nothing
const special_seasonal_case = nothing
    # Special case for running the seasonal model with muliple parameters being modified.
    # At the request of a reviewer for Cangi+ 2024. Note: You still have to change the individual parameters below.
    # OPTIONS: 
    # nothing - if not doing a seasonal run (note, this is not a string, it's the Julia nothing, similar to Python None)
    # "inclusive-peri" - Perihelion conditions, modifying all of exobase temperature, water in mesosphere, insolation.
    # "inclusive-mean" - Same as above but for the time halfway between perihelion and aphelion, either side.
    # "inclusive-ap" - Same as above, but for aphelion.
    
# Temperature
# -------------------------------------------------------------------
# This sets just the exobase temperature. Typically, the exobase temperature tracks the
# solar cycle. You don't HAVE to make them match, but if you don't, you need to be able to 
# interpret that choice and justify your choices when you write up the paper.
const temp_scenario = "mean"  # Temperature selection for the seasonal model run.
    # OPTIONS: 
    # min-P2, mean-P2, max-P2: uses exobase temps from Cangi+2023 (190, 210, 280) K.
    # mean, min, max: temps as in Cangi+ 2024 (175, 225, 275) K - goal for this one was evenly spaced.
    # isothermal (this will set a constant temperature at all alts - 225 K)

# Solar case
# -------------------------------------------------------------------
const SZA = 60  # Puts the model at dayside mean. Enter in degrees please.
const solar_scenario = "rhaps-case$(rhapscase)" 
    # Solar scenario definition. You can choose from different planet-sun distances or parts of the solar cycle.
    # ORBITAL DISTANCE OPTIONS: "perihelion" #  "meansundist" # "aphelion"; these are defined at solar mean. 
    #     NOTE: these options are only available for Mars at present.
    # SOLAR CYCLE OPTIONS: "solarmean" # "solarmax" # "solarmin"; these are defined at the mean AU. 
    # SPECIAL: "rhaps-case1", "rhaps-case2", "rhaps-case3": Venus around the sun, K1 Ceti, and Tau ceti.
    # NOTE: Not currently possible to mix orbital distance and solar cycle as I would have to generate more spectra.

    # TODO: Program the solar spectrum scaling in Julia and set AU as a parameter
const solarfile = "$(planet)-Inputs/$(lowercase(planet))solarphotonflux_$(solar_scenario).dat"

# Water
# -------------------------------------------------------------------
const water_case = "standard" # Amount of water in the atmosphere
    # OPTIONS: low, standard, high
    # for Venus: standard
const water_loc = "mesosphere" # Location to modify water abundance, if selecting "low" or "high" water case 
    # OPTIONS: "loweratmo", "everywhere", "mesosphere"

# VENUS OPTIONS:
const venus_special_water = false# true
const reinitialize_water_profile = false
# Whether to install a whole new water profile or just use the initial guess with modifications (for seasonal model)
if planet=="Venus"
    reinitialize_water_profile = venus_special_water==true ? true : false
elseif planet=="Mars"
    reinitialize_water_profile = seasonal_cycle==true ? false : true # should be off if trying to run simulations for seasons
end


# MARS DUST OPTIONS:
const dust_storm_on = false  # This adds a parcel of water at some altitude, sort of like if there was a dust storm. Haven't published on this.
    # OPTIONS: True, false
const H2O_excess = 250  # excess H2O in ppm
    # OPTIONS: Typical amounts are 100-300 ppm.
const HDO_excess = 0.350 # excess HDO in ppm (divide by 1000 to get ppb)
    # OPTIONS: 0.350 is reasonable


# Control which species (atoms, molecules) are modeled 
# =======================================================================================================

const ions_included = true
const converge_which = "both" 
    # OPTIONS: "ions", "neutrals", "both", "ions+nitrogen"

# Species lists
# -------------------------------------------------------------------
# Convention: Alphabetized, except D-bearing species should be mixed in after their H-bearing isotopologue. 
# this makes it easier to see which species have isotopologues.
# 
# WHAT DO THESE LISTS MEAN? 
# 
# new_[neutrals, ions]: These are species you want to add to the modeled atmosphere on THIS RUN.
#                       They should not have a density vector in the initial guess file.
#                       Their initial density guess will be either all 0, or loaded from a file 
#                       depending on what you specify for the use_nonzero_initial_profiles variable.
#                       Note that after you complete a successful run with new species,
#                       you must modify this file manually and enter those species into the 
#                       conv_[neutrals,ions] variable. No way around it!
#
# conv_[neutrals,ions]: These are species which have already been incorporated into the model atmosphere.
#                       They should already have a density vector in your initial guess file. 
#                       Typically you won't need to change these at each run, UNLESS you added new species 
#                       on the previous run.

# new_neutrals = [:CO2] # v0.1
# new_neutrals = [:Ar, :CO,  
#                  :Cl, :ClO, :ClCO, :HCl, :DCl,  # Chlorine species
#                  :H, :D, :H2, :HD, :H2O, :HDO,  # H and D species
#                  :HO2, :DO2,        
#                  :H2O2, :HDO2, :HOCO, :DOCO, 
#                  :N2,
#                  :O, :O1D, :O2, :O3, :OH, :OD,
#                  :S, :SO, :SO2, :SO3, :H2SO4, :HDSO4 # Sulfur species];
#                 ] # v0.2
# new_neutrals = [:N, :NO, :Nup2D, :N2O, :NO2]; # v0.4
# new_neutrals = [:C, :HCO, :DCO]; # v0.5
new_neutrals = [];

# const new_ions = [:CO2pl, :O2pl, :Opl, :HCOpl, :DCOpl, :HCO2pl, :DCO2pl]; # v0.3
# const new_ions = [:Arpl, :ArHpl, :ArDpl, :COpl, :Cpl, :CHpl, :Dpl, :DOCpl, :Hpl, 
#                    :H2pl, :HDpl, :H3pl, :H2Dpl, :H2Opl, :HDOpl, :H3Opl, :H2DOpl, :HO2pl, :HOCpl, :HNOpl, 
#                    :Npl, :NHpl, :N2pl, :N2Hpl, :N2Dpl, :NOpl, :N2Opl, :NO2pl, :OHpl, :ODpl]; # v0.4
const new_ions = [];

const conv_neutrals = Dict("Mars"=>[:Ar, :C, :CO, :CO2, # Argon and carbon species
                                    :H, :D, :H2, :HD, :H2O, :HDO,  # H and D species
                                    :HCO, :DCO, :HO2, :DO2,        
                                    :H2O2, :HDO2, :HOCO, :DOCO, 
                                    :N, :N2, :NO, :Nup2D, :N2O, :NO2, # Nitrogen species
                                    :O, :O1D, :O2, :O3, :OH, :OD], # Oxygen species
                           "Venus"=>[
                                     :Ar, :C, :CO, :CO2, 
                                     :Cl, :ClO, :ClCO, :HCl, :DCl,  # Chlorine species
                                     :H, :D, :H2, :HD, :H2O, :HDO,  # H and D species
                                     :HCO, :DCO, :HO2, :DO2,        
                                      :H2O2, :HDO2, :HOCO, :DOCO, 
                                      :N, :N2, :NO, :Nup2D, :N2O, :NO2,
                                      :O, :O1D, :O2, :O3, :OH, :OD,
                                      :S, :SO, :SO2, :SO3, :H2SO4, :HDSO4 # Sulfur species
                                    ] 
                           ); 

const conv_ions = Dict("Mars"=>[:Arpl, :ArHpl, :ArDpl, 
                                :Cpl, :CHpl, :COpl, :CO2pl, 
                                :Dpl, :DCOpl, :DOCpl, :DCO2pl, 
                                :Hpl,  :H2pl, :HDpl, :H3pl, :H2Dpl, 
                                :H2Opl, :HDOpl, :H3Opl, :H2DOpl, 
                                :HO2pl, :HCOpl, :HCO2pl, :HOCpl, :HNOpl,   
                                :Npl, :NHpl, :N2pl, :N2Hpl, :N2Dpl, :NOpl, :N2Opl, :NO2pl,
                                :Opl, :O2pl, :OHpl, :ODpl],
                       "Venus"=>[
                                 :Arpl, :ArHpl, :ArDpl, 
                                 :Cpl, :CHpl, :COpl, :CO2pl, 
                                 :Dpl, :DCOpl, :DOCpl, :DCO2pl, 
                                 :Hpl,  :H2pl, :HDpl, :H3pl, :H2Dpl, 
                                 :H2Opl, :HDOpl, :H3Opl, :H2DOpl, :HO2pl, 
                                 :HCOpl, :HCO2pl, :HOCpl, :HNOpl,   
                                 :Npl, :NHpl, :N2pl, :N2Hpl, :N2Dpl, :NOpl, :N2Opl, :NO2pl,
                                :Opl, :O2pl, :OHpl, :ODpl
                                ]
                      );

# More specific settings for controling the modeling of species
# -------------------------------------------------------------------
# Chemical species which should never update their densities, but may be chemical reactants.
const dont_compute_chemistry = []
const dont_compute_transport = []
const dont_compute_either_chem_or_transport = []  
    # OPTIONS: Any species included in the model. 
# if planet=="Mars" # To avoid convergence problems
#     append!(dont_compute_either_chem_or_transport,[:Ar])
# elseif planet=="Venus"
append!(dont_compute_chemistry,[:Ar])
# end
    
const assume_photochem_eq = false # whether to turn on photochemical equilibrium for short-lived species
const use_mahieux2021 = true # Whether to use mahieux 2021 eddy diffusion for Venus, if it's a Venus model

# Turn plots off and on
# =======================================================================================================
const make_P_and_L_plots = true  # Makes a 3-panel plot showing production and loss due to 1) chemistry, 
                                 # 2) transport, 3) sum of both. Turn off to save several minutes of 
                                 # runtime if you don't need to check for equilibrium.
    # OPTIONS: True, false

# Algorithm tolerances
# =======================================================================================================
const rel_tol = 1e-6
const abs_tol = 1e-12 

# Helpful options for adding new things to the model 
# =======================================================================================================
const do_chem = true   # If false, NO CHANGES due to chemistry will be computed
const do_trans = true  # If false, NO CHANGES due to transport will be computed
const use_ambipolar = true # Toggle ambipolar diffusion for ions. If False, ions will use molecular diffusion.
const use_molec_diff = true # Toggle molecular diffusion. If turned off, eddy diffusion remains active.

# New species stuff
const adding_new_species = false
const use_nonzero_initial_profiles = true
    # OPTIONS: 
    # true -- uses initial guess densities for species based on previous model output.
    # false -- sets species to zero density and lets the chemistry and transport build them up.

# New altitude ranges
const make_new_alt_grid = true # Set to true if extending the altitude grid.
const which_boundary_has_changed = "zmax" # Currently, lowering the altitude is being developed on another branch so 'zmin' is not supported
const set_zmax = make_new_alt_grid==true ? 5000e5 : 250e5  #new Zmax to set. Set to None 
const fillval = "nearest"
    # What to fill the new altitude entries with; OPTIONS:
    # "zeros": 0 everywhere
    # "nearest" : nearest value in the density array

