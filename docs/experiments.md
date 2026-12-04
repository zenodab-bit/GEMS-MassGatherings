# Experiments: comparisons, sweeps, per-replicate setups, branching

All set in `run.jl` (or your `my_*.jl` copy) and combinable.

## Comparing with and without events

Infections *at* events aren't the infections events *cause*: some would have happened later anyway, and onward infections elsewhere aren't counted. With `compare_without_events = true` the scenario runs twice: with events, and with the same setup but nobody going. Both use the same seeds, so replicate *r* of one pairs with replicate *r* of the other; each pair is identical up to the first event day, so later differences come from the events. `comparison.txt` checks this.

Results go to `Results/compare_<n>sims_<date and time>/`:

| File | Content |
|---|---|
| `with_events/`, `without_events/` | The two runs (validation and the per-event plots on `with_events/` only) |
| `comparison.txt` | Per metric (infections overall, among attendees and others, peak height and day): each run's mean and the paired difference, with a 95% interval (including 0: run more replicates). Also the extra infections per infection at events, as all pairs' extra infections over all pairs' infections at events (above 1: onward spread; below 1: some would have happened anyway). |
| `comparison.csv` | The values per pair |
| `comparison.png` | Daily infections with and without events, and the cumulative difference |

A few events can have a small effect next to the variation between runs, so comparisons may need more replicates. Pairs drift apart after the first event, so totals over long runs are noisiest. With a high attack rate, events mostly change *when* people are infected. A comparison takes twice as long.

## Sweeps

A sweep runs the comparison once per value of one setting (or only the runs with events, see below):

- `sweep_values`: the values, or `nothing` (default);
- `sweep_label`: their name in the output;
- `sweep`: a function returning the settings that change for a value.

`run.jl` has two ready-made sweeps; uncomment the one you want:

```julia
# 1. when the festival (category 1, one draw) happens
sweep_values = [10, 20, 30, 40, 50, 60, 70]
sweep_label = "event day"
sweep(day) = (; event_config = with_date(event_config, 1, day))

# 2. the events' transmission rate (global_rate in the TOML)
sweep_values = [0.1, 0.2, 0.3, 0.4]
sweep_label = "event transmission rate"
sweep(r) = (; rates = (; global_rate = r))
```

Any other rate works the same way, e.g. `(; rates = (; municipality_rate = m))`.

`with_date` needs `n_draws = 1`; for recurring categories, `with_date_range(event_config, id, (first, last))` moves the window. Both work for staged categories.

All values use the same seeds. If `sweep` only changes `event_config` and/or `global_rate`, the run without events is the same for every value and runs once: 7 values cost 8 runs instead of 14.

Results go to `Results/sweep_<n>sims_<date and time>/`: a `values/` folder with one `value_<value>/` per value (its runs and comparison), the shared `without_events/`, and `sweep.txt`, `.csv` and `.png` with one row or point per value. Two more plots show every replicate: `sweep_infected_at_events.png` (infected at events per value as boxplots, one panel per section, e.g. seated and standing) and, with the comparison, `sweep_extra_infections.png` (extra infections per value: mean with its 95% interval and the middle 50% of pairs, next to infected at events; and extra infections per infection at events as Σ extra / Σ infected at events, with a bootstrap 95% interval). `sweep.csv` is also rewritten after every value, so a stopped sweep keeps its table so far.

**Only the runs with events**: `sweep_compare = false` skips the runs without events. Faster, but the sweep then doesn't measure the events' effect (extra infections): per value it reports infections at events, total infections (with a 95% interval), infections among attendees and others, and the peak height and day. Each value's per-replicate table is `values/value_<value>/run_summary.csv`.

**Stopping and resuming**: a stopped sweep (Ctrl+C, a closed terminal, a crash) keeps every finished value. To continue it, set

```julia
resume_sweep = joinpath(@__DIR__, "Results", "sweep_100sims_2026-11-30_16-44-32")
```

and run again: finished values (those with a `comparison.csv`, or `run_summary.csv` with `sweep_compare = false`) are read back, the rest run into the same folder, and `sweep.txt` and `sweep.png` cover all of them. `sweep_values` may include new values, e.g. to extend a sweep. The run without events isn't rerun either: its infection logs are saved in `without_events/infection_logs.jld2` (about 4–5 MB per replicate on Saalekreis); a sweep started before this existed reruns it once. The seeds, replicates, `vary_per_replicate`, `histories`, threads, Julia version and `sweep_compare` must match the stopped sweep (checked; `gems_seed = nothing` takes its seed). Event and TOML settings aren't checked: keep them unchanged.

## Varying the setup per replicate

By default all replicates share one setup (events, attendees), so they show the epidemic's variation *given that draw*. If the draw happens to be unusual, every replicate inherits it, and more replicates don't change that. `vary_per_replicate` lets each replicate draw parts for itself:

| `vary_per_replicate` | Each replicate draws its own | Its spread then also shows |
|---|---|---|
| `[]` (default) | nothing | (only the epidemic's own randomness) |
| `[:attendance]` | who attends what | how much it matters *who* goes |

Event dates and sizes stay shared. Each replicate's draw comes from its own stream, so the same seeds give the same draws. `attendance.jld2` then holds one attendee list per replicate, and validation checks replicate 1's assignment. Replicates run one by one, a few seconds slower each.

## Branching

```julia
branch_day = 44   # the futures differ from this day on (nothing: no branching)
n_futures = 20    # futures per history
```

Every replicate (a **history**) runs `n_futures` times, identical up to day `branch_day - 1`; then GEMS's random generators are re-seeded so each **future** goes its own way. Future 1 is the history itself. The seeds come from `gems_seed`, the history and the future, so the same settings give the same futures. Use `n_simulations = 1` for futures of one situation.

**Picking histories**: `histories = [7]` runs only replicate 7, exactly as in the full run with the same `gems_seed` and settings (see [Rerunning a run](reproducibility.md#rerunning-a-run)). Several work too, e.g. `[3, 7]`.

Every future counts as a replicate; `event_results.csv` gets `history` and `future` columns. Comparisons and sweeps pair the same history and future.
