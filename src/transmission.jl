# ===========================================================================
# transmission.jl
#
# GEMS's transmission_probability for SettingRate: a contact infects with a
# fixed rate per setting type, the same for everyone. Households use a rate
# by household size; events (the GlobalSetting) use global_rate. No
# infection once the contact has recovered (GEMS alone would allow
# reinfection). Who meets whom at events is decided in contacts.jl; the
# validation's Infected row checks it.
# ===========================================================================

import GEMS.transmission_probability

# The rates, from the TOML's transmission_function parameters (GEMS builds
# one from there; run_scenario builds its own from the same table, with any
# `rates` overrides).
@with_kw struct SettingRate <: GEMS.TransmissionFunction
    household_rates::Vector{Float64}   # by household size: entry k for k members
    household_rate_large::Float64      # households larger than length(household_rates)
    schoolclass_rate::Float64
    schoolyear_rate::Float64
    school_rate::Float64
    schoolcomplex_rate::Float64
    office_rate::Float64
    department_rate::Float64
    workplace_rate::Float64
    workplacesite_rate::Float64
    municipality_rate::Float64
    global_rate::Float64               # every event: contacts at events infect with this

    function SettingRate(household_rates, household_rate_large, rates...)
        all(r -> 0 <= r <= 1, [household_rates; household_rate_large; rates...]) ||
            error("SettingRate: every transmission rate must be between 0 and 1.")
        return new(household_rates, household_rate_large, rates...)
    end
end

# The rate for a contact in `setting`.
setting_rate(tf::SettingRate, s::GEMS.Household) =
    (n = length(s.individuals); n <= length(tf.household_rates) ? tf.household_rates[n] : tf.household_rate_large)
setting_rate(tf::SettingRate, ::GEMS.SchoolClass)   = tf.schoolclass_rate
setting_rate(tf::SettingRate, ::GEMS.SchoolYear)    = tf.schoolyear_rate
setting_rate(tf::SettingRate, ::GEMS.School)        = tf.school_rate
setting_rate(tf::SettingRate, ::GEMS.SchoolComplex) = tf.schoolcomplex_rate
setting_rate(tf::SettingRate, ::GEMS.Office)        = tf.office_rate
setting_rate(tf::SettingRate, ::GEMS.Department)    = tf.department_rate
setting_rate(tf::SettingRate, ::GEMS.Workplace)     = tf.workplace_rate
setting_rate(tf::SettingRate, ::GEMS.WorkplaceSite) = tf.workplacesite_rate
setting_rate(tf::SettingRate, ::GEMS.Municipality)  = tf.municipality_rate
setting_rate(tf::SettingRate, ::GEMS.GlobalSetting) = tf.global_rate
setting_rate(::SettingRate, s::Setting) = error("SettingRate has no rate for setting type $(typeof(s)).")

# SettingRate from the TOML's [Pathogens.<name>.transmission_function.parameters],
# with `overrides` (a NamedTuple, e.g. (; global_rate = 0.1)) replacing values.
function setting_rate_from_toml(configfile::AbstractString; overrides = (;))
    pathogens = TOML.parsefile(configfile)["Pathogens"]
    length(pathogens) == 1 || error("Expected one pathogen in $configfile, found $(length(pathogens)).")
    params = only(values(pathogens))["transmission_function"]["parameters"]
    kw = merge(NamedTuple(Symbol(k) => v for (k, v) in params), overrides)
    fields = fieldnames(SettingRate)
    unknown = setdiff(keys(kw), fields)
    isempty(unknown) || error("Unknown transmission rate(s) $(join(unknown, ", ")); expected: $(join(fields, ", ")).")
    missing_ = setdiff(fields, keys(kw))
    isempty(missing_) || error("Transmission rate(s) missing in $configfile: $(join(missing_, ", ")).")
    return SettingRate(; kw...)
end

function GEMS.transmission_probability(
    transFunc::SettingRate,
    infecter::Individual,
    infected::Individual,
    setting::Setting,
    tick::Int16
)::Float64

    if -1 < recovery(infected) <= tick
        return 0.0
    end

    return setting_rate(transFunc, setting)
end
