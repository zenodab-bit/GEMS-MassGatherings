# ===========================================================================
# test.jl
#
# Quick end-to-end check after changing the code: run_scenario on a small
# synthetic population with its own config below, using most features, then
# the comparison without events, the same runs with assignment = :daily
# (checked against the first) and a small sweep. Results go to
# Results/test_<n>. Run from the project folder: julia -t 8 test/test.jl
# ===========================================================================

ENV["GKSwstype"] = "100"   # headless plotting; must be set before Plots loads

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using MassGatherings
using GEMS: runs, infections   # to check the daily assignment's infections

using TOML            # to write the test's own copy of the TOML


# === Test config ===

n_simulations = 2      # more than 1, so spreads and Z-scores are exercised
run_validation = true
compare_without_events = true
# also a small sweep (3 more runs) with per-replicate setups; false skips it
test_sweep = true
# also the first runs again with assignment = :daily (attendees picked each
# evening), checked against them; false skips it
test_daily = true
pop_size = 5_000       # synthetic population size

# The main TOML with a shorter run and more initial infections (0.0001
# would be under one person here), in a temporary file for GEMS.
config = TOML.parsefile(joinpath(@__DIR__, "..", "config", "config_concert_covid.toml"))
config["Simulation"]["StopCriterion"]["parameters"]["limit"] = 60
config["Simulation"]["StartCondition"]["parameters"]["fraction"] = 0.005
test_configfile = tempname() * ".toml"
open(io -> TOML.print(io, config), test_configfile, "w")

gems_seed = 42    # fixed, so test runs can be compared with each other

# an event rate other than the TOML's, to exercise run_scenario's rates override
rates = (; global_rate = 0.2)

# two sections, :section mode, core + loyalty + cross-section contacts
category_1 = Category(
    id = 1,
    name = "festival",
    date_range = (10, 30),
    sections = [
        EventSection(id=1, name="seated", n_range=(40,60), mean_contacts=4.0, std_contacts=6.0),
        EventSection(id=2, name="standing", n_range=(80,120), mean_contacts=8.0, std_contacts=12.0)
    ],
    n_draws = 2,
    min_age = 18,
    age_weights = [0.5, 0.35, 0.15],
    sex_weights = [0.6, 0.4],
    core = 0.1,
    loyalty = 0.2,
    cross_section_mean_contacts = 1.0,
    cross_section_std_contacts = 2.0,
    section_mode = :section
)

# one section, core + loyalty, default demographics
category_2 = Category(
    id = 2,
    name = "sport",
    date_range = (5, 40),
    sections = [
        EventSection(id=1, name="", n_range=(50,80), mean_contacts=6.0, std_contacts=9.0)
    ],
    n_draws = 3,
    min_age = 16,
    core = 0.2,
    loyalty = 0.3
)

# two sections, :event mode
category_3 = Category(
    id = 3,
    name = "concert",
    date_range = (15, 45),
    sections = [
        EventSection(id=1, name="front", n_range=(30,50), mean_contacts=10.0, std_contacts=15.0),
        EventSection(id=2, name="back", n_range=(60,90), mean_contacts=3.0, std_contacts=5.0)
    ],
    n_draws = 2,
    min_age = 18,
    max_age = 70,
    core = 0.1,
    loyalty = 0.2,
    cross_section_mean_contacts = 0.5,
    cross_section_std_contacts = 1.0,
    section_mode = :event
)

# staged: 5 restaurants, then 2 stadiums with 10% from the restaurants
category_4 = StagedCategory(
    id = 4,
    name = "football",
    date_range = (14, 28),
    n_draws = 2,
    stages = [
        Stage(name = "restaurants", min_age = 16,
              venues = [Venue(name = "r$i", n_range = (20, 40), mean_contacts = 3.0, std_contacts = 4.0) for i in 1:5]),
        Stage(name = "match", overlap = 0.1, min_age = 10, max_age = 90,
              venues = [Venue(name = "stadium$i", n_range = (300, 500), mean_contacts = 8.0, std_contacts = 12.0) for i in 1:2]),
    ]
)

event_config = EventConfig(
    categories = [category_1, category_2, category_3, category_4],
    age_boundaries = [45, 65],
    age_dist = [0.211, 0.347, 0.442],
    sex_dist = [[0.420, 0.580], [0.395, 0.605], [0.426, 0.574]]
)

validate_config(event_config)


# === Run ===

setup_seed = config["Simulation"]["seed"]

# test_1, test_2, ...: the first number not used yet
results_dir = normpath(joinpath(@__DIR__, "..", "Results"))
test_number = findfirst(i -> !isdir(joinpath(results_dir, "test_$i")), 1:typemax(Int))

scenario = (;
    rates,
    configfile = test_configfile,
    synthetic = (; n = pop_size),
    n_simulations,
    setup_seed,
    gems_seed,
    run_validation,
    label = "Test simulation",
    results_dir,
    results_name = "test_$test_number",
    # a rerun needs test.jl (it holds the config) and the main TOML
    run_info_files = [joinpath(@__DIR__, "test.jl"), joinpath(@__DIR__, "..", "config", "config_concert_covid.toml")],
    run_info = (; pop_size))

try
    first_run = compare_without_events ? run_comparison(event_config; scenario...).with :
                                         run_scenario(event_config; scenario...)

    # the same runs with attendees picked each evening during the run instead
    # of all at setup: must pick the same people and give the same infections
    if test_daily
        daily = run_scenario(event_config; scenario..., assignment = :daily,
                             results_name = "test_$test_number/daily")
        infected(r) = [sort(collect(zip(infections(rd).tick, infections(rd).id_b))) for rd in runs(r.bd)]
        daily.setups == first_run.setups ||
            error("assignment = :daily picked other attendees than assignment at setup.")
        infected(daily) == infected(first_run) ||
            error("assignment = :daily gave other infections than assignment at setup.")
        println("\nassignment = :daily: same attendees and infections as at setup.")
    end

    # moves the football's 10-day window; only the events change, so the
    # run without events is shared
    if test_sweep
        sweep_settings = (; vary_per_replicate = [:attendance],
            sweep_label = "football window start",
            sweep = start -> (; event_config = with_date_range(event_config, 4, (start, start + 10))))
        run_sweep(event_config; scenario..., sweep_settings...,
            results_name = "test_$test_number/sweep", sweep_values = [10, 30])
        # resumed with one more value: 10 and 30 are read back, the run
        # without events comes from its saved logs, only 50 runs
        run_sweep(event_config; scenario..., sweep_settings...,
            results_name = nothing, resume = joinpath(results_dir, "test_$test_number", "sweep"),
            sweep_values = [10, 30, 50])
        # only the runs with events
        run_sweep(event_config; scenario..., sweep_settings...,
            results_name = "test_$test_number/sweep_no_compare", sweep_values = [10, 30], compare = false)
    end
finally
    rm(test_configfile; force=true)
end

println("End test")
