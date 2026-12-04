# ===========================================================================
# sweeps.jl
#
# run_sweep (the comparison with and without events for a list of values
# of one setting, or only the runs with events), resuming a stopped sweep,
# the date helpers with_date and with_date_range, and the sweep summary
# (sweep.txt, .csv, .png, and the per-value plots sweep_infected_at_events.png
# and sweep_extra_infections.png).
# ===========================================================================

## === Sweeps ===

# event_config with category `category_id`'s date_range replaced.
function with_date_range(event_config::EventConfig, category_id::Integer, date_range::Tuple{Int,Int})
    i = findfirst(c -> c.id == category_id, event_config.categories)
    i === nothing && error("No category with id $category_id in event_config.")
    categories = copy(event_config.categories)
    c = categories[i]
    categories[i] = typeof(c)(c; date_range)   # Category or StagedCategory, the rest unchanged
    return EventConfig(event_config; categories)
end

# The same with the category on one day; only for n_draws = 1, since draws
# of a category can't share a day.
function with_date(event_config::EventConfig, category_id::Integer, day::Integer)
    i = findfirst(c -> c.id == category_id, event_config.categories)
    i === nothing && error("No category with id $category_id in event_config.")
    n = event_config.categories[i].n_draws
    n <= 1 || error("Category $category_id has n_draws = $n, and its draws can't all be on day $day. " *
                    "Use with_date_range to move its date window instead.")
    return with_date_range(event_config, category_id, (Int(day), Int(day)))
end

# Runs the comparison with and without events once per value in
# sweep_values. sweep(value) returns the run_scenario settings for that
# value as a NamedTuple, e.g.
#   sweep(day) = (; event_config = with_date(event_config, 1, day))
# Anything not returned stays as in kwargs. All values use the same seeds.
#
# If sweep only ever returns event_config and/or rates = (; global_rate),
# the run without events is the same for every value, so it runs once (the
# shortcut). Its infection logs are saved (without_events/infection_logs.jld2)
# so a resumed sweep doesn't have to run it again.
#
# compare = false: only the runs with events, no run without events; the
# summary then has infections at events, total infections and the peak per
# value, but not the events' effect (extra infections).
#
# resume = the folder of a stopped sweep: values already finished there are
# read back instead of run again, the rest run into the same folder. The
# seeds, replicates, threads and comparison setting must match (checked);
# gems_seed = nothing takes the stopped sweep's.
#
# Results go to Results/<results_name> (default sweep_<n>sims_<date and
# time>): values/value_<v>/ per value, the shared without_events/ with the
# shortcut, and sweep.txt, .csv, .png (sweep.csv also after every value).
# Returns (; summary, folder).
function run_sweep(event_config::EventConfig;
                   sweep::Function,
                   sweep_values::AbstractVector,
                   sweep_label::AbstractString = "value",
                   n_simulations::Integer,
                   gems_seed = nothing,
                   run_validation::Bool = true,
                   compare::Bool = true,
                   resume = nothing,
                   results_dir::AbstractString = default_results_dir(),
                   results_name = nothing,
                   kwargs...)

    isempty(sweep_values) && error("sweep_values is empty.")
    allunique(sweep_values) || error("sweep_values has repeated values: $(sweep_values).")
    isnothing(gems_seed) || gems_seed isa Integer ||
        error("gems_seed must be nothing or an integer, got $(repr(gems_seed)).")

    if isnothing(resume)
        name = something(results_name,
            "sweep_$(n_simulations)sims_$(Dates.format(Dates.now(), "yyyy-mm-dd_HH-MM-SS"))")
        # absolute: the runs inside are placed by full path
        folder = normpath(abspath(joinpath(results_dir, name)))
    else
        isnothing(results_name) || error("Give either resume or results_name, not both.")
        folder = resume_folder(resume, results_dir)
        gems_seed = check_resume(folder; gems_seed, n_simulations, compare, kwargs)
    end
    # picked once, so every run uses it
    gems_seed_used = isnothing(gems_seed) ? rand(RandomDevice(), 0:typemax(Int64)) : Int64(gems_seed)
    mkpath(folder)
    open(io -> TOML.print(io, Dict("compare" => compare, "sweep_label" => sweep_label)),
         joinpath(folder, "sweep_settings.toml"), "w")

    kwargs = population_loaded_once(kwargs)
    overrides = [sweep(v) for v in sweep_values]
    for (v, o) in zip(sweep_values, overrides)
        o isa NamedTuple ||
            error("sweep($v) returned $(typeof(o)); it must return settings like (; event_config = ...).")
    end
    # only the events change: event_config, and/or rates with only global_rate
    # (the events' rate, unused without events)
    events_only = all(overrides) do o
        all(k -> k == :event_config || (k == :rates && keys(o.rates) == (:global_rate,)), keys(o))
    end

    # a value is finished once its per-replicate table is written (last)
    value_folder(v) = joinpath(folder, "values", "value_$v")
    table_file(v) = joinpath(value_folder(v), compare ? "comparison.csv" : "run_summary.csv")
    finished = [isfile(table_file(v)) for v in sweep_values]
    to_run = count(!, finished)

    n_runs = to_run * (compare && !events_only ? 2 : 1) + (compare && events_only && to_run > 0 ? 1 : 0)
    println("\n=== Sweep: $(length(sweep_values)) values of $sweep_label" *
            (isnothing(resume) ? "" : ", $(length(sweep_values) - to_run) already finished in $folder") *
            ", $n_runs runs of $n_simulations replicate(s) (" *
            (!compare ? "no runs without events" :
             events_only ? "one run without events for all values" : "one run without events per value") * ") ===")

    # shared settings; each value's own override them
    shared = (; kwargs..., n_simulations, gems_seed = gems_seed_used, results_dir)
    settings_for(o) = merge(shared, Base.structdiff(o, NamedTuple{(:event_config,)}))
    config_for(o) = get(o, :event_config, event_config)

    # the shared run without events: its saved logs if there are any, else run it
    shared_without = nothing
    if compare && events_only && to_run > 0
        logs_file = joinpath(folder, "without_events", "infection_logs.jld2")
        if isfile(logs_file)
            println("\n######## Without events: logs from $logs_file ########")
            logs = JLD2.load(logs_file, "logs")
            n_expected = length(something(get(kwargs, :histories, nothing), 1:n_simulations))
            length(logs) == n_expected ||
                error("$logs_file has $(length(logs)) replicates, this sweep $n_expected.")
            shared_without = (; logs)
        else
            println("\n######## Without events (shared by every value) ########")
            shared_without = run_scenario(config_for(overrides[1]); settings_for(overrides[1])...,
                run_validation = false, events_on = false,
                results_name = joinpath(folder, "without_events"))
            JLD2.save(logs_file, "logs", slim_log.(run_logs(shared_without)))
            println("Saved: without_events/infection_logs.jld2 (for resuming)")
        end
    end

    rows = []
    for (v, o, done) in zip(sweep_values, overrides, finished)
        if done
            println("\n######## $sweep_label = $v: finished earlier, read from $(table_file(v)) ########")
            df = CSV.read(table_file(v), DataFrame)
        else
            println("\n######## $sweep_label = $v: with events ########")
            with = run_scenario(config_for(o); settings_for(o)..., run_validation,
                                results_name = joinpath(value_folder(v), "with_events"))
            df = if !compare
                write_run_table(with, value_folder(v))
            else
                without = if events_only
                    shared_without
                else
                    println("\n######## $sweep_label = $v: without events ########")
                    run_scenario(config_for(o); settings_for(o)..., run_validation = false, events_on = false,
                                 results_name = joinpath(value_folder(v), "without_events"))
                end
                compare_runs(with, without, value_folder(v))
            end
        end
        push!(rows, compare ? summarise_comparison(v, df) : summarise_run(v, df))
        # the table so far, so a stopped sweep keeps it
        CSV.write(joinpath(folder, "sweep.csv"), DataFrame(identity.(rows)))
    end

    summary = DataFrame(identity.(rows))   # identity. gives the rows one concrete type
    write_sweep_summary(summary, sweep_label, compare, events_only, gems_seed_used, folder;
                        resumed = length(sweep_values) - to_run)
    return (; summary, folder)
end


# === Resuming ===

# The folder of the sweep to resume: a path, or a name in results_dir.
function resume_folder(resume, results_dir)
    for f in (resume, joinpath(results_dir, resume))
        isdir(f) && return normpath(abspath(f))
    end
    error("resume: no folder $resume (nor in $results_dir).")
end

# Checks that the stopped sweep in `folder` ran with the same seeds,
# replicates, threads and comparison setting; returns its gems_seed.
function check_resume(folder; gems_seed, n_simulations, compare, kwargs)
    settings_file = joinpath(folder, "sweep_settings.toml")
    was_compare = isfile(settings_file) ? TOML.parsefile(settings_file)["compare"] : true
    was_compare == compare ||
        error("The sweep in $folder ran with compare = $was_compare; resume it with the same.")

    # any finished run of it holds the settings
    values_dir = joinpath(folder, "values")
    value_dirs = isdir(values_dir) ? filter(d -> startswith(d, "value_"), readdir(values_dir)) : String[]
    candidates = [joinpath(folder, "without_events");
                  [joinpath(values_dir, d, "with_events") for d in value_dirs]]
    info_files = [joinpath(c, "run_info", "run_info.toml") for c in candidates]
    i = findfirst(isfile, info_files)
    isnothing(i) && error("Nothing to resume in $folder: no finished run in it.")
    info = TOML.parsefile(info_files[i])
    run, env = info["run"], info["environment"]

    seed = run["gems_seed"]
    isnothing(gems_seed) || gems_seed == seed ||
        error("The sweep in $folder used gems_seed = $seed, not $gems_seed: set it to $seed or to nothing.")
    mismatch(what, was, now) = error("The sweep in $folder ran with $what = $was, now $now: " *
                                     "use the same to resume it (or start a new sweep).")
    run["n_simulations"] == n_simulations || mismatch("n_simulations", run["n_simulations"], n_simulations)
    vary = string.(collect(get(kwargs, :vary_per_replicate, Symbol[])))
    run["vary_per_replicate"] == vary || mismatch("vary_per_replicate", run["vary_per_replicate"], vary)
    histories = get(kwargs, :histories, nothing)
    string(run["histories"]) == string(something(histories, "nothing")) ||
        mismatch("histories", run["histories"], histories)
    env["threads"] == Threads.nthreads() || mismatch("threads", env["threads"], Threads.nthreads())
    env["interactive_threads"] == Threads.nthreads(:interactive) ||
        mismatch("interactive threads", env["interactive_threads"], Threads.nthreads(:interactive))
    env["julia_version"] == string(VERSION) || mismatch("Julia version", env["julia_version"], VERSION)
    return seed
end


# === Without comparison (compare = false) ===

# One row per replicate of the run with events; saved as run_summary.csv.
function write_run_table(with, folder)
    attendee_ids = attendee_ids_per_replicate(with)
    rows = []
    for (r, inf_log) in enumerate(run_logs(with))
        daily = daily_infections(inf_log, with.last_day)
        attendees = count(in(attendee_ids(r)), inf_log.id_b)
        push!(rows, (replicate = r, total = nrow(inf_log),
                     infected_at_events = count(==('g'), inf_log.setting_type),
                     attendees, others = nrow(inf_log) - attendees,
                     peak = maximum(daily), peak_day = argmax(daily) - 1))
    end
    df = DataFrame(identity.(rows))
    mkpath(folder)
    CSV.write(joinpath(folder, "run_summary.csv"), df)
    return df
end


# === Sweep summary ===

# Mean of x and its 95% interval (mean ± 1.96 std / √n); NaN bounds for n = 1.
function mean_interval(x)
    m = mean(x)
    length(x) > 1 || return (mean=m, lo=NaN, hi=NaN)
    half = 1.96 * std(x) / sqrt(length(x))
    return (mean=m, lo=m - half, hi=m + half)
end

# One value's comparison table as one summary row.
function summarise_comparison(value, df)
    extra = mean_interval(df.total_with .- df.total_without)
    return (
        value = value,
        pairs = nrow(df),
        pairs_identical_before_events = count(df.identical_before_first_event),
        infected_at_events = mean(df.infected_at_events),
        extra_infections = extra.mean, extra_lo = extra.lo, extra_hi = extra.hi,
        extra_attendees = mean(df.attendees_with .- df.attendees_without),
        extra_others = mean(df.others_with .- df.others_without),
        extra_per_event_infection = extra_per_event_infection(df),
        peak_change = mean(df.peak_with .- df.peak_without),
        peak_day_change = mean(df.peak_day_with .- df.peak_day_without),
        peak_day_without = mean(df.peak_day_without),
    )
end

# One value's run table (compare = false) as one summary row.
function summarise_run(value, df)
    total = mean_interval(df.total)
    return (
        value = value,
        replicates = nrow(df),
        infected_at_events = mean(df.infected_at_events),
        total_infections = total.mean, total_lo = total.lo, total_hi = total.hi,
        infections_attendees = mean(df.attendees),
        infections_others = mean(df.others),
        peak = mean(df.peak),
        peak_day = mean(df.peak_day),
    )
end

# Saves sweep.csv, sweep.txt (also shown on screen) and sweep.png.
function write_sweep_summary(summary, sweep_label, compare, events_only, gems_seed_used, folder; resumed = 0)
    mkpath(folder)
    CSV.write(joinpath(folder, "sweep.csv"), summary)

    filename = joinpath(folder, "sweep.txt")
    n_reps = compare ? summary.pairs[1] : summary.replicates[1]
    open(filename, "w") do io
        println(io, "=== Sweep over $sweep_label ===")
        println(io, "Values: $(join(summary.value, ", ")); $n_reps " *
                    (compare ? "replicate pair(s)" : "replicate(s)") * " each")
        println(io, "GEMS seed: $gems_seed_used (the same for every run)")
        resumed > 0 &&
            println(io, "Resumed: $resumed of $(nrow(summary)) values were finished in an earlier run of this sweep.")

        if compare
            println(io, events_only ?
                "One run without events, shared by every value (only the events change between values)." :
                "One run without events per value (the swept setting changes more than the events).")
            all(summary.pairs_identical_before_events .== summary.pairs) ||
                println(io, "✗ Some pairs are not identical before the first event day: see the values' " *
                            "comparison.txt. Their differences are not only the events' effect.")
            println(io, "\nPer value: extra infections = with events minus without (mean over pairs, " *
                        "95% interval for the mean); the other columns are means over pairs.")
            cols = [("Infected at events", :infected_at_events), ("Extra infections", :extra_infections),
                    ("Extra: attendees", :extra_attendees), ("Extra: others", :extra_others),
                    ("Extra per event inf.", :extra_per_event_infection), ("Peak change", :peak_change),
                    ("Peak day change", :peak_day_change)]
            interval_cols, interval_name = (:extra_lo, :extra_hi), "extra"
        else
            println(io, "No runs without events (compare = false): the events' effect (extra infections) " *
                        "isn't measured, only what happens in the runs with events.")
            println(io, "\nPer value: means over replicates; 95% interval for the mean total infections.")
            cols = [("Infected at events", :infected_at_events), ("Total infections", :total_infections),
                    ("Infections: attendees", :infections_attendees), ("Infections: others", :infections_others),
                    ("Peak", :peak), ("Peak day", :peak_day)]
            interval_cols, interval_name = (:total_lo, :total_hi), "total"
        end

        println(io, rpad(sweep_label, 12), " | ", join([rpad(c[1], 21) for c in cols], " | "),
                " | 95% interval ($interval_name)")
        println(io, "-"^(15 + 24 * length(cols) + 20))
        for r in eachrow(summary)
            lo, hi = r[interval_cols[1]], r[interval_cols[2]]
            interval = isnan(lo) ? "n/a" : "$(fmt(lo)) to $(fmt(hi))"
            println(io, rpad(string(r.value), 12), " | ",
                    join([rpad(string(fmt(r[c[2]])), 21) for c in cols], " | "), " | ", interval)
        end
        if compare
            println(io, "\nExtra per event infection: all pairs' extra infections / all pairs' infections at events. " *
                        "Above 1, the events cause more infections than happen at them (onward spread); " *
                        "below 1, some event infections would have happened later anyway.")
            println(io, "Peak day without events, for reference: $(join(unique(fmt.(summary.peak_day_without)), ", ")).")
            println(io, "Each value's own results and comparison are in values/value_<value>/.")
        else
            println(io, "\nEach value's own results are in values/value_<value>/ (per replicate: run_summary.csv).")
        end
    end
    println("\n", read(filename, String))

    plot_sweep(summary, sweep_label, compare, joinpath(folder, "sweep.png"))
    details = plot_sweep_details(summary.value, sweep_label, compare, folder)
    println("Saved: sweep.txt, sweep.csv, sweep.png", join(", " .* details))
end

# Against the swept value. With comparison: extra infections (with the 95%
# interval) and infections at events, and extra infections per event
# infection. Without: total infections (with the interval) and infections
# at events.
function plot_sweep(summary, sweep_label, compare, filename)
    x = summary.value
    if compare
        p1 = plot(title="Effect of the events", xlabel=sweep_label, ylabel="Infections",
            legend=:outertopright)
        has_interval = !any(isnan, summary.extra_lo)
        plot!(p1, x, summary.extra_infections, label="Extra infections (with minus without)",
            color=PLOT_COLORS.green, linewidth=2, marker=:circle,
            yerror=has_interval ? (summary.extra_infections .- summary.extra_lo,
                                   summary.extra_hi .- summary.extra_infections) : nothing)
        plot!(p1, x, summary.infected_at_events, label="Infected at events (direct count)",
            color=PLOT_COLORS.vermillion, linewidth=2, marker=:square)
        hline!(p1, [0], color=:gray, linestyle=:dot, label="")

        p2 = plot(title="Extra infections per infection at events (Σ extra / Σ infected)", xlabel=sweep_label,
            ylabel="Ratio", legend=false)
        plot!(p2, x, summary.extra_per_event_infection, color=PLOT_COLORS.blue, linewidth=2, marker=:circle)
        hline!(p2, [1], color=:gray, linestyle=:dot)
    else
        has_interval = !any(isnan, summary.total_lo)
        p1 = plot(title="Total infections (mean, 95% interval)", xlabel=sweep_label, ylabel="Infections",
            legend=false)
        plot!(p1, x, summary.total_infections, color=PLOT_COLORS.blue, linewidth=2, marker=:circle,
            yerror=has_interval ? (summary.total_infections .- summary.total_lo,
                                   summary.total_hi .- summary.total_infections) : nothing)

        p2 = plot(title="Infected at events (mean)", xlabel=sweep_label, ylabel="Infections", legend=false)
        plot!(p2, x, summary.infected_at_events, color=PLOT_COLORS.vermillion, linewidth=2, marker=:square)
    end

    p = plot(p1, p2, layout=(2, 1), size=(1000, 800), dpi=300; PLOT_MARGINS...)
    savefig(p, filename)
end


# === Per-value plots (read from values/value_<v>/) ===

# Section colours: blue and vermillion first, like the seated (blue) and
# standing (red) plots of the concert talk.
const SWEEP_SECTION_COLORS = [PLOT_COLORS.blue, PLOT_COLORS.vermillion, PLOT_COLORS.green,
                              PLOT_COLORS.orange, PLOT_COLORS.purple, PLOT_COLORS.skyblue]

# x positions of the swept values: the values themselves if they are
# numbers (box width from the smallest gap), else 1, 2, ... labelled.
function sweep_positions(values)
    if all(v -> v isa Real, values)
        x = Float64.(collect(values))
        gaps = diff(sort(unique(x)))
        return (; x, width = isempty(gaps) ? 0.7 : 0.7 * minimum(gaps), ticks = :auto)
    end
    return (; x = collect(1.0:length(values)), width = 0.7,
              ticks = (1:length(values), string.(collect(values))))
end

# Two plots per sweep, from the files each value left in values/:
# - sweep_infected_at_events.png: infected at events per replicate, one
#   boxplot per value, one panel per section label (more than 6 labels:
#   all events together).
# - sweep_extra_infections.png (comparison only): extra infections per pair
#   (mean, 95% interval, middle 50% of pairs) with infected at events, and
#   extra infections per infection at events as a ratio of totals
#   (Σ extra / Σ infected at events) with a bootstrap 95% interval over pairs.
# Returns the names of the files saved.
function plot_sweep_details(values, sweep_label, compare, folder)
    value_dir(v) = joinpath(folder, "values", "value_$v")
    pos = sweep_positions(values)
    saved = String[]

    # --- infected at events, by section label ---
    rows = DataFrame(x = Float64[], replicate = Int[], label = String[], infected = Int[])
    for (x, v) in zip(pos.x, values)
        dir = joinpath(value_dir(v), "with_events")
        isfile(joinpath(dir, "event_results.csv")) && isfile(joinpath(dir, "events.csv")) || continue
        ev = CSV.read(joinpath(dir, "events.csv"), DataFrame)
        er = CSV.read(joinpath(dir, "event_results.csv"), DataFrame)
        er = innerjoin(er, select(ev, :id => :event_id, :label => ByRow(string) => :label), on = :event_id)
        per = combine(groupby(er, [:replicate, :label]), :infected_at_event => sum => :infected)
        append!(rows, DataFrame(x = x, replicate = per.replicate, label = per.label, infected = per.infected))
    end
    if !isempty(rows)
        labels = unique(rows.label)
        if length(labels) > 6
            rows = combine(groupby(rows, [:x, :replicate]), :infected => sum => :infected)
            rows.label = fill("all events", nrow(rows))
            labels = ["all events"]
        end
        panels = map(enumerate(labels)) do (i, l)
            sub = rows[rows.label .== l, :]
            boxplot(sub.x, sub.infected; color = SWEEP_SECTION_COLORS[mod1(i, length(SWEEP_SECTION_COLORS))],
                bar_width = pos.width, markersize = 3, legend = false, xticks = pos.ticks,
                title = l == "all events" ? "Infected at events" : "Infected at events: $l",
                xlabel = sweep_label, ylabel = "Infected")
        end
        p = plot(panels...; layout = (length(labels), 1), size = (1000, 450 * length(labels)), dpi = 300,
                 PLOT_MARGINS...)
        savefig(p, joinpath(folder, "sweep_infected_at_events.png"))
        push!(saved, "sweep_infected_at_events.png")
    end

    # --- extra infections (comparison only) ---
    compare || return saved
    rng = MersenneTwister(1)   # fixed: the same intervals every time
    stats = []
    for (x, v) in zip(pos.x, values)
        file = joinpath(value_dir(v), "comparison.csv")
        isfile(file) || continue
        df = CSV.read(file, DataFrame)
        extra = df.total_with .- df.total_without
        n = length(extra)
        ratio_of(idx) = sum(df.infected_at_events[idx]) > 0 ?
            sum(extra[idx]) / sum(df.infected_at_events[idx]) : NaN
        boots = filter(!isnan, [ratio_of(rand(rng, 1:n, n)) for _ in 1:2000])
        ci = mean_interval(extra)
        push!(stats, (; x, mean = ci.mean, lo = ci.lo, hi = ci.hi,
            q25 = quantile(extra, 0.25), q75 = quantile(extra, 0.75),
            infected = mean(df.infected_at_events), ratio = ratio_of(1:n),
            ratio_lo = isempty(boots) ? NaN : quantile(boots, 0.025),
            ratio_hi = isempty(boots) ? NaN : quantile(boots, 0.975)))
    end
    isempty(stats) && return saved
    s = DataFrame(identity.(stats))
    # ribbon widths around `mid`; no interval (one pair) draws none
    band(mid, lo, hi) = (replace(mid .- lo, NaN => 0.0), replace(hi .- mid, NaN => 0.0))

    p1 = plot(title = "Extra infections caused by the events (with minus without, same seed)",
        xlabel = sweep_label, ylabel = "Infections", legend = :topright, xticks = pos.ticks)
    plot!(p1, s.x, s.mean; ribbon = band(s.mean, s.q25, s.q75), fillalpha = 0.15, linewidth = 0,
        color = PLOT_COLORS.purple, label = "Middle 50% of pairs")
    plot!(p1, s.x, s.mean; ribbon = band(s.mean, s.lo, s.hi), fillalpha = 0.35, linewidth = 2.5,
        color = PLOT_COLORS.purple, label = "Extra infections (mean, 95% interval)")
    plot!(p1, s.x, s.infected; color = :black, linestyle = :dash, linewidth = 2,
        label = "Infected at events (mean)")
    hline!(p1, [0]; color = :gray, linestyle = :dot, label = "")

    # early values with few infections at events have huge intervals: keep
    # the axis to the ratios themselves (and 0 and 1), clip the bands
    finite = filter(isfinite, s.ratio)
    ylo = min(isempty(finite) ? 0.0 : minimum(finite), 0.0) - 0.5
    yhi = max(isempty(finite) ? 1.0 : maximum(finite), 1.0) + 0.5
    clipped = any(<(ylo), s.ratio_lo) || any(>(yhi), s.ratio_hi)
    p2 = plot(s.x, s.ratio; ribbon = band(s.ratio, s.ratio_lo, s.ratio_hi), fillalpha = 0.25, linewidth = 2,
        color = PLOT_COLORS.purple, legend = false, ylims = (ylo, yhi), xticks = pos.ticks,
        title = "Extra infections per infection at events (Σ extra / Σ infected, 95% interval" *
                (clipped ? ", clipped)" : ")"),
        xlabel = sweep_label, ylabel = "Ratio")
    hline!(p2, [1]; color = :black, linestyle = :dash, linewidth = 1)
    hline!(p2, [0]; color = :gray, linestyle = :dot, linewidth = 1)

    p = plot(p1, p2; layout = (2, 1), size = (1000, 900), dpi = 300, PLOT_MARGINS...)
    savefig(p, joinpath(folder, "sweep_extra_infections.png"))
    push!(saved, "sweep_extra_infections.png")
    return saved
end
