# ===========================================================================
# config/user_config.jl
#
# The events of a simulation; how to run it is in run.jl. Every field is
# explained in src/config.jl and docs/events.md.
# ===========================================================================

# GEMS settings (pathogen, contacts and transmission rates per setting,
# including the events' global_rate, simulation length, setup seed)
configfile = joinpath(@__DIR__, "config_concert_covid.toml")

# Epidemic seed (initial infections, contacts, infections, disease course):
# nothing for a new one every run (printed and saved), or a number to repeat
# a run (with the same number of threads). The setup (events, attendance)
# uses the TOML's seed.
gems_seed = nothing

# festival: two sections, no core or loyalty
category_1 = Category(
    id = 1,
    name = "festival",
    date_range = (20, 20),
    sections = [
        # Contacts from the RESTART 3.0 concert (MONID poster, Fig. 1A: contacts
        # within 1.5 m for at least 30 s over the whole event). Seated: median 11,
        # IQR 8-14; standing: median 26, IQR 19-32; sd ~ IQR / 1.35. The 1/2
        # cross-section contacts below are taken off, so the totals match.
        EventSection(id=1, name="seated", n_range=(583,583), mean_contacts=10.0, std_contacts=3.9),
        EventSection(id=2, name="standing", n_range=(576,576), mean_contacts=25.0, std_contacts=9.4)
    ],
    n_draws = 1,
    min_age = 18,
    max_age = 999,
    # no age_weights / sex_weights: uses the DigiHero age_dist and sex_dist below
    core = 0.0,
    loyalty = 0.0,
    cross_section_mean_contacts = 1.0,
    cross_section_std_contacts = 2.0,
    section_mode = :event   # :event or :section
)

# sport: a 10% core group, one section; switched off (n_draws = 0)
category_2 = Category(
    id = 2,
    name = "sport",
    date_range = (10, 40),
    sections = [
        EventSection(id=1, name="", n_range=(300,400), mean_contacts=8.0, std_contacts=12.0)
    ],
    n_draws = 0,
    min_age = 16,
    max_age = 999,
    age_weights = [0.45, 0.40, 0.15],
    sex_weights = [0.55, 0.45],
    core = 0.1,
    loyalty = 0
)

# A staged category (docs/events.md): a match, then 10 restaurants, 30% of
# whose guests come from the match.
 category_3 = StagedCategory(
     id = 3,
     name = "football",
     date_range = (45, 45),
     n_draws = 0,
     stages = [
         Stage(name = "match", min_age = 6,
               venues = [Venue(name = "stadium", n_range = (20000, 25000), mean_contacts = 10.0, std_contacts = 15.0)]),
         Stage(name = "restaurants", overlap = 0.3, min_age = 16,
               venues = [Venue(name = "restaurant$i", n_range = (40, 80), mean_contacts = 4.0, std_contacts = 6.0) for i in 1:10]),
     ]
 )

# Attendee demographics for categories without their own weights, from the
# DigiHero study (event attendees, 2024): age groups <=45, 46-64, >=65.
# sex_dist per age group is [female, male] (GEMS: sex 1 = female, 2 = male),
# from the cultural-event cluster's female:male ratios 1.38, 1.53, 1.35.
event_config = EventConfig(
    categories = [category_1],
    age_boundaries = [45, 64],
    age_dist = [0.2139, 0.3425, 0.4436],
    sex_dist = [[0.580, 0.420], [0.605, 0.395], [0.574, 0.426]]
)

validate_config(event_config)

println("End user_config")