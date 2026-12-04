# ===========================================================================
# exact_test.jl
#
# Exact regression test: runs a fixed set of scenarios with fixed seeds and
# either saves everything they write as a reference, or checks that the
# current code reproduces a saved reference exactly. The same code, seeds
# and thread count give identical results, so any difference is a change in
# behaviour. Made for moving event attendance to the event day
# (day_assignment_recap.md), whose refactoring steps must change no result.
#
#   julia -t 8 test/exact_test.jl save    <folder> [case ...]
#   julia -t 8 test/exact_test.jl compare <folder> [case ...]
#   julia test/exact_test.jl check <folder> [case ...]   (compares the last
#     compare run's folders again, without rerunning)
#
# --daily (with compare or check, anywhere after the mode) runs every case
# with assignment = :daily: attendees picked each evening during the run
# instead of all at setup. It must give the same results as the reference.
#
# Cases (default: all four):
#   synthetic  - test.jl's config (staged categories, so replicates run one
#                by one): a comparison with and without events, and a sweep
#                with vary_per_replicate = [:attendance]
#   batch      - the same config without its staged category: one GEMS batch
#   branching  - replicate 2 only (histories), branch_day 20, 2 futures
#   saalekreis - config/user_config.jl (the concert) on the Saalekreis
#                population, 3 replicates, gems_seed 2026 (needs ~4 GB)
#
# save writes <folder>/<case>/ and refuses a case that is already there.
# The configs are frozen: the synthetic one is written out below, and save
# copies the TOML and config/user_config.jl into <folder>/frozen/, which
# every later run uses. save also refuses code with uncommitted changes in
# src/ (a reference must come from a known commit) and a commit or thread
# count other than the folder's meta.toml.
#
# compare reruns the cases into <folder>_compare/<case>/ and compares every
# file the runs wrote (CSV, text and JLD2: attendance, infection logs, stage
# passes), except plots and run_info/. Differences go to the screen and
# <folder>_compare/report.txt; the exit code is 1 if there are any. With
# --daily the folder is <folder>_compare_daily.
# ===========================================================================

ENV["GKSwstype"] = "100"   # headless plotting; must be set before Plots loads

import Pkg
Pkg.activate(joinpath(@__DIR__, ".."))

using MassGatherings
using GEMS: runs, infections
using DataFrames, JLD2, TOML, Dates

const REPO = normpath(joinpath(@__DIR__, ".."))
const ALL_CASES = ["synthetic", "batch", "branching", "saalekreis"]


## === Arguments and checks ===

usage() = error("Usage: julia -t 8 test/exact_test.jl save|compare|check <folder> [case ...] [--daily]; cases: $(join(ALL_CASES, ", ")).")
const DAILY = "--daily" in ARGS
const ARGS_ = filter(!=("--daily"), ARGS)
length(ARGS_) >= 2 && ARGS_[1] in ("save", "compare", "check") || usage()
const MODE = ARGS_[1]
const FOLDER = normpath(abspath(ARGS_[2]))
const CASES = length(ARGS_) > 2 ? ARGS_[3:end] : ALL_CASES
all(in(ALL_CASES), CASES) || usage()
DAILY && MODE == "save" && error("--daily is for compare and check: references come from the default mode.")
# passed to every run; left out by default, so older commits can still save references
const ASSIGNMENT = DAILY ? (; assignment = :daily) : (;)

git(args...) = readchomp(`git -C $REPO $([args...])`)
const COMMIT = git("rev-parse", "HEAD")
const CODE_CHANGES = git("status", "--porcelain", "--", "src", "Project.toml", "Manifest.toml")
const ENV_INFO = Dict("threads" => Threads.nthreads(), "interactive_threads" => Threads.nthreads(:interactive),
                      "julia" => string(VERSION))

meta_file = joinpath(FOLDER, "meta.toml")
meta = isfile(meta_file) ? TOML.parsefile(meta_file) : nothing

if MODE == "save"
    isempty(CODE_CHANGES) ||
        error("Uncommitted changes in the code:\n$CODE_CHANGES\nA reference must come from a committed version.")
    if !isnothing(meta)
        meta["commit"] == COMMIT ||
            error("$FOLDER holds references from commit $(meta["commit"]); the code is at $COMMIT.")
        for (k, v) in ENV_INFO
            meta[k] == v || error("$FOLDER was saved with $k = $(meta[k]); this run has $v.")
        end
    end
    for case in CASES
        isdir(joinpath(FOLDER, case)) && error("$(joinpath(FOLDER, case)) exists already: references are never overwritten.")
    end
else
    isnothing(meta) && error("No reference in $FOLDER (meta.toml missing).")
    for (k, v) in ENV_INFO
        MODE == "check" || meta[k] == v || error("The reference was saved with $k = $(meta[k]); this run has $v. Use the same, " *
                              "e.g. julia -t $(meta["threads"]).")
    end
    for case in CASES
        haskey(meta["cases"], case) || error("The reference in $FOLDER has no case \"$case\".")
    end
end


## === Frozen configs ===

frozen(file) = joinpath(FOLDER, "frozen", file)

# copies of the TOML and the user config, and the synthetic cases' TOML (as
# test.jl makes it: 60 days, more initial infections); made once by save
function freeze_configs()
    mkpath(frozen(""))
    for file in ("config_concert_covid.toml", "user_config.jl")
        isfile(frozen(file)) || cp(joinpath(REPO, "config", file), frozen(file))
    end
    if !isfile(frozen("config_synthetic.toml"))
        config = TOML.parsefile(frozen("config_concert_covid.toml"))
        config["Simulation"]["StopCriterion"]["parameters"]["limit"] = 60
        config["Simulation"]["StartCondition"]["parameters"]["fraction"] = 0.005
        open(io -> TOML.print(io, config), frozen("config_synthetic.toml"), "w")
    end
end

# test.jl's event config as of 91896c0; staged = false leaves out the
# staged category, so the replicates run as one GEMS batch
function synthetic_event_config(; staged::Bool = true)
    festival = Category(
        id = 1, name = "festival", date_range = (10, 30),
        sections = [
            EventSection(id=1, name="seated", n_range=(40,60), mean_contacts=4.0, std_contacts=6.0),
            EventSection(id=2, name="standing", n_range=(80,120), mean_contacts=8.0, std_contacts=12.0)
        ],
        n_draws = 2, min_age = 18, age_weights = [0.5, 0.35, 0.15], sex_weights = [0.6, 0.4],
        core = 0.1, loyalty = 0.2, cross_section_mean_contacts = 1.0, cross_section_std_contacts = 2.0,
        section_mode = :section)
    sport = Category(
        id = 2, name = "sport", date_range = (5, 40),
        sections = [EventSection(id=1, name="", n_range=(50,80), mean_contacts=6.0, std_contacts=9.0)],
        n_draws = 3, min_age = 16, core = 0.2, loyalty = 0.3)
    concert = Category(
        id = 3, name = "concert", date_range = (15, 45),
        sections = [
            EventSection(id=1, name="front", n_range=(30,50), mean_contacts=10.0, std_contacts=15.0),
            EventSection(id=2, name="back", n_range=(60,90), mean_contacts=3.0, std_contacts=5.0)
        ],
        n_draws = 2, min_age = 18, max_age = 70, core = 0.1, loyalty = 0.2,
        cross_section_mean_contacts = 0.5, cross_section_std_contacts = 1.0, section_mode = :event)
    football = StagedCategory(
        id = 4, name = "football", date_range = (14, 28), n_draws = 2,
        stages = [
            Stage(name = "restaurants", min_age = 16,
                  venues = [Venue(name = "r$i", n_range = (20, 40), mean_contacts = 3.0, std_contacts = 4.0) for i in 1:5]),
            Stage(name = "match", overlap = 0.1, min_age = 10, max_age = 90,
                  venues = [Venue(name = "stadium$i", n_range = (300, 500), mean_contacts = 8.0, std_contacts = 12.0) for i in 1:2]),
        ])
    return EventConfig(
        categories = staged ? [festival, sport, concert, football] : [festival, sport, concert],
        age_boundaries = [45, 65],
        age_dist = [0.211, 0.347, 0.442],
        sex_dist = [[0.420, 0.580], [0.395, 0.605], [0.426, 0.574]])
end

# the frozen config/user_config.jl, in a module of its own
function frozen_user_config()
    m = Module(:FrozenUserConfig)
    Core.eval(m, :(using MassGatherings))
    Base.include(m, frozen("user_config.jl"))
    # names defined by the include are newer than this function's code
    return Base.invokelatest(getglobal, m, :event_config), Base.invokelatest(getglobal, m, :configfile)
end


## === The cases ===

# everything a run returns that no file holds: its infection logs and
# stage passes, next to the files it wrote
function save_raw(result)
    JLD2.save(joinpath(result.run_folder, "exact_raw.jld2"),
              "logs", [infections(rd) for rd in runs(result.bd)],
              "stage_passes", result.stage_passes)
end

synthetic_scenario(results_dir) = (;
    rates = (; global_rate = 0.2),
    configfile = frozen("config_synthetic.toml"),
    synthetic = (; n = 5_000),
    n_simulations = 2,
    gems_seed = 42,
    run_validation = true,
    label = "Exact test",
    results_dir)

function run_case(case, results_dir)
    if case == "synthetic"
        event_config = synthetic_event_config()
        scenario = synthetic_scenario(results_dir)
        c = run_comparison(event_config; scenario..., ASSIGNMENT..., results_name = "comparison")
        save_raw(c.with)
        save_raw(c.without)
        run_sweep(event_config; scenario..., ASSIGNMENT..., vary_per_replicate = [:attendance],
                  sweep_label = "football window start",
                  sweep = start -> (; event_config = with_date_range(event_config, 4, (start, start + 10))),
                  sweep_values = [10, 30], results_name = "sweep")
    elseif case == "batch"
        save_raw(run_scenario(synthetic_event_config(staged = false); synthetic_scenario(results_dir)..., ASSIGNMENT...,
                              results_name = "batch"))
    elseif case == "branching"
        save_raw(run_scenario(synthetic_event_config(); synthetic_scenario(results_dir)..., ASSIGNMENT...,
                              histories = [2], branch_day = 20, n_futures = 2, results_name = "branching"))
    elseif case == "saalekreis"
        event_config, configfile = frozen_user_config()
        save_raw(run_scenario(event_config;
            configfile,
            population = joinpath(REPO, "data", "people_Saalekreis.jld2"),
            settings_file = nothing,
            n_simulations = 3,
            gems_seed = 2026,
            run_validation = true,
            label = "Exact test",
            results_dir,
            ASSIGNMENT...,
            results_name = "saalekreis"))
    end
end


## === Comparing two folders ===

# the files compared: all but plots and run_info/ (dates, code version)
function compared_files(root)
    files = String[]
    for (dir, _, names) in walkdir(root), name in names
        rel = relpath(joinpath(dir, name), root)
        (endswith(name, ".png") || "run_info" in splitpath(rel)) && continue
        push!(files, rel)
    end
    return sort!(files)
end

# where two values differ, as text
function where_differs(a, b)
    typeof(a) == typeof(b) || return " (types $(typeof(a)) vs $(typeof(b)))"
    if a isa DataFrame
        names(a) == names(b) || return " (columns $(names(a)) vs $(names(b)))"
        nrow(a) == nrow(b) || return " ($(nrow(a)) vs $(nrow(b)) rows)"
        r = findfirst(i -> !isequal(a[i, :], b[i, :]), 1:nrow(a))
        return isnothing(r) ? "" : " (first at row $r: $(NamedTuple(a[r, :])) vs $(NamedTuple(b[r, :])))"
    elseif a isa AbstractDict
        keys(a) == keys(b) || return " (keys differ: $(length(symdiff(collect(keys(a)), collect(keys(b))))) not in both)"
        k = findfirst(k -> !isequal(a[k], b[k]), collect(keys(a)))
        isnothing(k) && return ""
        key = collect(keys(a))[k]
        return " (at $(repr(key))$(where_differs(a[key], b[key])))"
    elseif a isa AbstractVector
        length(a) == length(b) || return " (length $(length(a)) vs $(length(b)))"
        i = findfirst(i -> !isequal(a[i], b[i]), eachindex(a))
        return isnothing(i) ? "" : " (at element $i$(where_differs(a[i], b[i])))"
    end
    return " ($(repr(a)) vs $(repr(b)))"
end

# GEMS numbers infections from a counter its threads share, so which
# infection of a day gets which number depends on thread timing, even with
# the same seed; the infections themselves don't. Infection logs are
# therefore compared with each infection named by (day, infectee), which is
# unique (nobody is infected twice on one day), its source pointing to that
# name, and the rows in that order.
#
# Until 91896c0, people carried 9 event columns that GEMS copied onto its
# individuals, so its infection logs repeat them for infecter (_a) and
# infectee (_b). Attendance now lives in a register instead: those columns
# are gone on purpose and left out of the comparison.
const OLD_EVENT_COLUMNS = [string(c, s) for c in ("category_ids", "draw_ids", "section_ids", "stage_ids",
    "event_dates", "mean_event_contacts", "std_event_contacts", "cross_section_mean_contacts",
    "cross_section_std_contacts") for s in ("_a", "_b")]

function canonical(x)
    x isa AbstractVector && return map(canonical, x)
    x isa AbstractDict && return Dict(k => canonical(v) for (k, v) in x)
    x isa DataFrame && hasproperty(x, :infection_id) && hasproperty(x, :source_infection_id) || return x
    name = Dict(i => (Int(t), Int(b)) for (i, t, b) in zip(x.infection_id, x.tick, x.id_b))
    df = select(x, Not(["infection_id"; intersect(OLD_EVENT_COLUMNS, names(x))]))
    df.source_infection_id = [get(name, s, (-1, Int(s))) for s in x.source_infection_id]
    return sort!(df, [:tick, :id_b])
end

# text with the run's own folder replaced and line endings unified. GEMS's
# R0 counts the infections caused by the first 1% of infections by number,
# so it depends on the thread-timed numbering above: masked.
normalise(text, root) = replace(text, "\r\n" => "\n", root => "<ROOT>", replace(root, "\\" => "/") => "<ROOT>",
                                r"^R0: .*$"m => "R0: (masked: depends on GEMS's thread-timed infection numbers)")

function compare_folders(ref, new)
    diffs = String[]
    ref_files, new_files = compared_files(ref), compared_files(new)
    for f in setdiff(ref_files, new_files)
        push!(diffs, "$f: missing in the new run")
    end
    for f in setdiff(new_files, ref_files)
        push!(diffs, "$f: not in the reference")
    end
    for f in intersect(ref_files, new_files)
        a, b = joinpath(ref, f), joinpath(new, f)
        if endswith(f, ".jld2")
            da, db = canonical(JLD2.load(a)), canonical(JLD2.load(b))
            if Set(keys(da)) != Set(keys(db))
                push!(diffs, "$f: holds $(sort(collect(keys(da)))) vs $(sort(collect(keys(db))))")
                continue
            end
            for k in sort(collect(keys(da)))
                isequal(da[k], db[k]) || push!(diffs, "$f: \"$k\" differs$(where_differs(da[k], db[k]))")
            end
        else
            la = split(normalise(read(a, String), ref), "\n")
            lb = split(normalise(read(b, String), new), "\n")
            i = findfirst(i -> i > length(la) || i > length(lb) || la[i] != lb[i], 1:max(length(la), length(lb)))
            isnothing(i) && continue
            line(l, i) = i <= length(l) ? repr(String(l[i])) : "(no line)"
            push!(diffs, "$f: first difference at line $i:\n    reference: $(line(la, i))\n    new:       $(line(lb, i))")
        end
    end
    return length(ref_files), diffs
end


## === Run ===

if MODE == "save"
    freeze_configs()
    for case in CASES
        println("\n######## Exact test: saving case $case ########")
        run_case(case, joinpath(FOLDER, case))
        global meta = something(meta, Dict{String,Any}("commit" => COMMIT, ENV_INFO..., "cases" => Dict{String,Any}()))
        meta["cases"][case] = Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS")
        open(io -> TOML.print(io, meta), meta_file, "w")   # after each case, so finished ones count
    end
    println("\nSaved references for $(join(CASES, ", ")) in $FOLDER (commit $COMMIT).")
else
    out = FOLDER * (DAILY ? "_compare_daily" : "_compare")
    report = String[]
    n_failed = 0
    for case in CASES
        if MODE == "compare"
            println("\n######## Exact test: rerunning case $case ########")
            rm(joinpath(out, case); force = true, recursive = true)
            run_case(case, joinpath(out, case))
        end
        n_files, diffs = compare_folders(joinpath(FOLDER, case), joinpath(out, case))
        global n_failed += !isempty(diffs)
        push!(report, isempty(diffs) ? "✓ $case: all $n_files files identical" :
                      "✗ $case: $(length(diffs)) difference(s) in $n_files files\n" * join("  " .* diffs, "\n"))
    end
    text = "Exact test against $FOLDER\nreference: commit $(meta["commit"]); this code: commit $COMMIT" *
           (isempty(CODE_CHANGES) ? "" : " with uncommitted changes") *
           "; $(ENV_INFO["threads"]) thread(s); assignment " * (DAILY ? ":daily" : "default") * "\n\n" * join(report, "\n") * "\n"
    mkpath(out)
    write(joinpath(out, "report.txt"), text)
    println("\n", text)
    n_failed > 0 && exit(1)
end
