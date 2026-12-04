# ===========================================================================
# contacts.jl
#
# GEMS's sample_contacts! for the two contact methods named in the TOML:
# NegBinContacts for normal settings, EventContacts for the GlobalSetting
# (events). Also daily_global_setting!, which puts each day's attendees in
# the GlobalSetting and runs the extra passes for staged categories.
# ===========================================================================

import GEMS: sample_contacts!


# === NegBin Contact Sampling for normal settings ===

@with_kw mutable struct NegBinContacts <: GEMS.ContactSamplingMethod
    mean_contacts::Float64
    std_contacts::Float64
end

# n distinct contacts (n from sample_n_contacts) among the others present:
# distinct offsets from ego, so no repeats and never ego itself.
function GEMS.sample_contacts!(
    indivs::Vector{Individual},
    csm::NegBinContacts,
    setting::Setting,
    individual_index::Int,
    present_individuals::Vector{Individual},
    tick::Int16,
    replace::Bool,
    rng::Xoshiro
)
    empty!(indivs)
    length(present_individuals) <= 1 && return indivs

    n_contacts = min(sample_n_contacts(rng, csm.mean_contacts, csm.std_contacts), length(present_individuals) - 1)
    n_contacts <= 0 && return indivs

    offsets = sample(rng, 1:(length(present_individuals)-1), n_contacts, replace=false)

    resize!(indivs, n_contacts)
    for i in 1:n_contacts
        contact_index = mod(individual_index + offsets[i] - 1, length(present_individuals)) + 1
        indivs[i] = present_individuals[contact_index]
    end

    return indivs
end


# === Event Contact Sampling ===

# event_of: person id => the event they attend in the running day and pass,
# set by daily_global_setting! with each day's list. rosters: attendees
# present by section (one event) and by draw, built once per day and pass.
# pass: the running pass (stage s in pass s, normal events in 1).
# pass_infections: (person id, day) => pass, for passes > 1.
@with_kw mutable struct EventContacts <: GEMS.ContactSamplingMethod
    cached_tick::Int16 = Int16(-1)
    cached_pass::Int = 0
    pass::Int = 1
    event_of::Dict{Int32,Event} = Dict{Int32,Event}()
    rosters::Dict{NTuple{4,Int},Vector{Individual}} = Dict{NTuple{4,Int},Vector{Individual}}()
    draw_rosters::Dict{NTuple{3,Int},Vector{Individual}} = Dict{NTuple{3,Int},Vector{Individual}}()
    pass_infections::Dict{Tuple{Int32,Int16},Int} = Dict{Tuple{Int32,Int16},Int}()
end

# The pass an event belongs to: stage s in pass s, normal events in 1.
event_pass(stage_id) = max(Int(stage_id), 1)

# An event's section (one event) and its draw, as roster keys.
section_key(e::Event) = (e.category_id, e.draw_id, e.stage_id, e.section_id)
draw_key(e::Event) = (e.category_id, e.draw_id, e.stage_id)

# Dead, severely ill or hospitalised people don't go to their events that
# day: they neither infect nor take up contact slots (GEMS alone would
# still let others draw them as contacts). Milder cases still go.
absent_from_events(x::Individual, tick::Int16) =
    GEMS.is_dead(x, tick) || GEMS.is_severe(x, tick) || GEMS.is_hospitalized(x, tick)

# Contacts of ego at its event this day and pass: within its section (or
# venue) at its own rate, plus cross-section contacts within the draw.
function GEMS.sample_contacts!(
    indivs::Vector{Individual},
    event_contacts::EventContacts,
    setting::GEMS.GlobalSetting,
    individual_index::Int,
    present_individuals::Vector{Individual},
    tick::Int16,
    replace::Bool,
    rng::Xoshiro
)
    empty!(indivs)
    ego = present_individuals[individual_index]

    pass = event_contacts.pass
    if event_contacts.cached_tick != tick || event_contacts.cached_pass != pass
        empty!(event_contacts.rosters)
        empty!(event_contacts.draw_rosters)
        n_absent = 0
        for x in present_individuals
            e = get(event_contacts.event_of, GEMS.id(x), nothing)
            e === nothing && continue
            if absent_from_events(x, tick)
                n_absent += 1
                continue
            end
            push!(get!(() -> Individual[], event_contacts.rosters, section_key(e)), x)
            push!(get!(() -> Individual[], event_contacts.draw_rosters, draw_key(e)), x)
        end
        event_contacts.cached_tick = tick
        event_contacts.cached_pass = pass
        n_absent > 0 && @debug "Day $tick, pass $pass: $n_absent assigned attendee(s) absent (dead, severe or hospitalised)"
    end

    e = get(event_contacts.event_of, GEMS.id(ego), nothing)
    e === nothing && return indivs
    absent_from_events(ego, tick) && return indivs

    section_roster = get(event_contacts.rosters, section_key(e), nothing)
    same_section_others = section_roster === nothing ? Individual[] : filter(x -> x !== ego, section_roster)

    n_within = min(sample_n_contacts(rng, e.mean_contacts, e.std_contacts), length(same_section_others))
    if n_within > 0
        append!(indivs, sample(rng, same_section_others, n_within, replace=false))
    end

    # cross-section contacts at the category's rate (0 keeps sections apart)
    if e.cross_section_mean_contacts > 0
        draw_roster = get(event_contacts.draw_rosters, draw_key(e), nothing)
        if draw_roster !== nothing
            same_section_set = Set(section_roster === nothing ? Individual[] : section_roster)
            cross_others = filter(x -> x !== ego && x ∉ same_section_set, draw_roster)
            n_cross = min(sample_n_contacts(rng, e.cross_section_mean_contacts, e.cross_section_std_contacts), length(cross_others))
            if n_cross > 0
                append!(indivs, sample(rng, cross_others, n_cross, replace=false))
            end
        end
    end

    return indivs
end


# === GlobalSetting membership per day ===

# The GlobalSetting gets only each day's attendees: same results, much less
# work. Run once per simulation as the Batch's `setup`, with the run's
# register (`attendees`: event id => rows in the population table, whose
# ids are `ids`). Each day's lists, one per pass, are built from the
# register when the day comes, with a lookup person id => event for
# EventContacts; a stepmod swaps in the next day's list at the end of each
# day. Before building day t's lists it calls fill_through!(t), which may
# fill the register up to day t (the evening fill); by default the register
# is already full. The lists keep population order (the GlobalSetting's
# order at setup), which is what makes the results identical to having
# everyone in the GlobalSetting. Errors if an attendee isn't in GEMS's
# population or is at two events of one day and pass. events_on = false
# keeps the GlobalSetting empty (the run without events), but the register
# is still filled.
#
# Stage s > 1 of a staged category runs as an extra pass in the stepmod,
# with its infections recorded in pass_infections. Pass order doesn't
# matter: people infected today only become infectious later. GEMS's
# deactivate! does nothing for the GlobalSetting, so the extra passes
# can't switch it off for the next day.
function daily_global_setting!(sim, events::Vector{Event}, attendees::Dict{String,Vector{Int}},
                               ids::AbstractVector; fill_through! = day -> nothing,
                               events_on::Bool = true)
    gs = settings(sim, GlobalSetting)[1]
    csm = gs.contact_sampling_method

    everyone = gs.individuals   # the whole population, in its order
    position = Dict{Int32,Int}(GEMS.id(ind) => k for (k, ind) in enumerate(everyone))

    events_on_day = Dict{Int16,Vector{Event}}()
    for e in events
        push!(get!(() -> Event[], events_on_day, Int16(e.date)), e)
    end

    by_day = Dict{Tuple{Int16,Int},Vector{Individual}}()      # (day, pass) => attendees
    event_of = Dict{Tuple{Int16,Int},Dict{Int32,Event}}()     # (day, pass) => (person id => event)
    last_pass = Dict{Int16,Int}()                             # day => its number of passes

    # day t's lists, from the register (filled up to day t first)
    function build_day!(t)
        fill_through!(t)
        for e in get(events_on_day, t, Event[])
            rows = attendees[e.id]
            isempty(rows) && continue
            key = (t, event_pass(e.stage_id))
            list = get!(() -> Individual[], by_day, key)
            lookup = get!(() -> Dict{Int32,Event}(), event_of, key)
            for row in rows
                pid = Int32(ids[row])
                k = get(position, pid, 0)
                k == 0 && error("Person $pid attends event $(e.id) but is not in GEMS's population.")
                haskey(lookup, pid) &&
                    error("Person $pid is at events $(lookup[pid].id) and $(e.id), both on day $(e.date), pass $(key[2]).")
                lookup[pid] = e
                push!(list, everyone[k])
            end
            last_pass[t] = max(get(last_pass, t, 1), key[2])
        end
        for ((d, _), list) in by_day
            d == t && sort!(list, by = ind -> position[GEMS.id(ind)])
        end
    end

    nobody = Individual[]
    no_events = Dict{Int32,Event}()
    function set_list!(t, p)
        gs.individuals = events_on ? get(by_day, (t, p), nobody) : nobody
        csm.event_of = events_on ? get(event_of, (t, p), no_events) : no_events
    end

    # the passes after GEMS's own, on day t
    function extra_passes!(s, t)
        (events_on && !GEMS.is_dormant(s)) || return
        for p in 2:get(last_pass, t, 1)
            set_list!(t, p)
            csm.pass = p
            not_yet = [ind for ind in gs.individuals if !GEMS.infected(ind)]
            GEMS.spread_infection!(gs, s, GEMS.pathogen(s))
            for ind in not_yet
                GEMS.infected(ind) && (csm.pass_infections[(Int32(GEMS.id(ind)), t)] = p)
            end
        end
        csm.pass = 1
    end

    # the evening: today's extra passes, then tomorrow's lists
    function next_day!(s)
        t = tick(s)
        extra_passes!(s, t)
        build_day!(t + Int16(1))
        set_list!(t + Int16(1), 1)
    end

    build_day!(tick(sim))                  # first day
    set_list!(tick(sim), 1)
    previous = sim.stepmod                 # keep any stepmod already set
    sim.stepmod = s -> (previous(s); next_day!(s))
    return sim
end

