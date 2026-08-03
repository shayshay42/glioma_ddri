using Serialization
using SHA

# Minimal historical schemas. The archived objects were serialized from Main,
# so matching names and fields are sufficient to read them without loading the
# PK/PD model or its package environment.
struct ConditionalOutput
    doses::Vector{Float64}
    loss::Float64
    ftv::Float64
    drug_auc::Float64
    tumor_auc::Float64
    trajectory::Array{Float64,2}
end

struct ConditionalOutput2
    doses::Vector{Float64}
    loss::Float64
    ftv::Float64
    drug_auc::Float64
    tumor_auc::Float64
    drug2_auc::Float64
    trajectory::Array{Float64,2}
end

struct Patient
    idx::Int
    ode_parameters::Vector{Float64}
    scaling::Vector{Float64}
    output_measures::Dict{String,ConditionalOutput}
end

struct Patient2
    idx::Int
    ode_parameters::Vector{Float64}
    scaling::Vector{Float64}
    output_measures::Dict{String,ConditionalOutput2}
end

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const ARCHIVE = joinpath(REPO_ROOT, "artifacts", "rg-gumbel-softmax-2024-02-27")
const RAW = joinpath(ARCHIVE, "raw")
const DATA = joinpath(ARCHIVE, "data")

const RAW_400 = joinpath(
    RAW,
    "rg_probmask_2AUCloss_2_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_400patients.jls",
)
const RAW_50 = joinpath(
    RAW,
    "rg_probmask_2AUCloss_ADAM_temp2_lr0.1_2024-02-27_50patients_newoutputs.jls",
)
const EXPECTED_400_SHA256 = "2a59d33d8c04c3cc572af358e62585397a92cf6c11bd54681c39a19ea2de6899"
const EXPECTED_50_SHA256 = "b828f5710bf14bb14deb9f95191be730ec84bacdb479fef4d8992cfd67085a1a"

# model/rg_params.jl defines Cl2 at position 19 in the ordered ODE vector.
const CL2_PARAMETER_INDEX = 19

# model/rg_dosing2.jl calls spaced_list(139, 18, 10, 0): 18 treatment
# days followed by 10 days off, for five 28-day cycles (90 administrations).
const DOSE_DAYS = reduce(vcat, (collect(start:(start + 17)) for start in 0:28:112))

# Explicit order used by scripts/prototype/plotting/post_process_plots.jl and
# preserved in the archived Panel B Plotly document.
const PANEL_B_CONDITIONS = [
    "1.0e-5effect",
    "1.0e-5avg_effect",
    "0.001effect",
    "0.001avg_effect",
    "0.1effect",
    "0.1avg_effect",
    "0.25effect",
    "0.25avg_effect",
    "0.5effect",
    "0.5avg_effect",
    "0.75effect",
    "0.75avg_effect",
    "0.9effect",
    "0.9avg_effect",
    "0.99999effect",
    "0.99999avg_effect",
    "random_effect",
    "none",
    "random",
    "random_discrete",
    "half",
    "min",
    "optimal",
    "max",
]

sha256_file(path::String) = bytes2hex(open(sha256, path))

function rank_by(patients, value)
    order = sortperm(patients; by=patient -> (value(patient), patient.idx))
    Dict(
        patients[patient_index].idx => rank
        for (rank, patient_index) in enumerate(order)
    )
end

function export_panel_a(patients::AbstractVector, output_path::String)
    length(patients) == 400 || error("expected 400 patients, got $(length(patients))")
    length(DOSE_DAYS) == 90 || error("expected 90 dose days")
    all(patient -> length(patient.output_measures["optimal"].doses) == 90, patients) ||
        error("Panel A contains a non-90-event schedule")

    cl2(patient) = patient.ode_parameters[CL2_PARAMETER_INDEX]
    objective(patient) = patient.output_measures["optimal"].loss
    cl2_rank = rank_by(patients, cl2)
    loss_rank = rank_by(patients, objective)

    open(output_path, "w") do io
        println(
            io,
            "patient_id,cl2,optimal_loss,rank_sorted_by_cl2,rank_sorted_by_loss," *
            "dose_event,day,nominal_dose_mg,administered_dose_mg",
        )
        for patient in sort(patients; by=patient -> patient.idx)
            doses = patient.output_measures["optimal"].doses
            for (event, (day, nominal_dose)) in enumerate(zip(DOSE_DAYS, doses))
                # The historical callback caps an impulse at 1920*1.7 = 3264 mg.
                administered_dose = min(nominal_dose, 3264.0)
                println(
                    io,
                    patient.idx, ',', cl2(patient), ',', objective(patient), ',',
                    cl2_rank[patient.idx], ',', loss_rank[patient.idx], ',', event, ',',
                    day, ',', nominal_dose, ',', administered_dose,
                )
            end
        end
    end
end

function export_panel_b(patients::AbstractVector, output_path::String)
    length(patients) == 50 || error("expected 50 patients, got $(length(patients))")
    all(
        patient -> all(condition -> haskey(patient.output_measures, condition), PANEL_B_CONDITIONS),
        patients,
    ) || error("Panel B is missing one or more expected conditions")

    open(output_path, "w") do io
        println(io, "patient_id,condition_index,condition,loss_normalized")
        for patient in sort(patients; by=patient -> patient.idx)
            for (condition_index, condition) in enumerate(PANEL_B_CONDITIONS)
                output = patient.output_measures[condition]
                println(io, patient.idx, ',', condition_index, ',', condition, ',', output.loss)
            end
        end
    end
end

sha256_file(RAW_400) == EXPECTED_400_SHA256 || error("400-patient archive SHA-256 mismatch")
sha256_file(RAW_50) == EXPECTED_50_SHA256 || error("50-patient archive SHA-256 mismatch")

patients400 = deserialize(RAW_400)
patients50 = deserialize(RAW_50)
all(patient -> patient isa Patient, patients400) || error("unexpected 400-patient schema")
all(patient -> patient isa Patient2, patients50) || error("unexpected 50-patient schema")

mkpath(DATA)
panel_a_path = joinpath(DATA, "panel_a_optimal_dose_schedules.csv")
panel_b_path = joinpath(DATA, "panel_b_condition_losses.csv")
export_panel_a(patients400, panel_a_path)
export_panel_b(patients50, panel_b_path)

println("Exported figure tables")
println("  Panel A: ", panel_a_path, " (36,000 rows, SHA-256 ", sha256_file(panel_a_path), ")")
println("  Panel B: ", panel_b_path, " (1,200 rows, SHA-256 ", sha256_file(panel_b_path), ")")
