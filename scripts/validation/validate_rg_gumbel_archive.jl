using Serialization
using SHA
using Statistics

# Minimal historical schemas. The archived objects were serialized from Main,
# so defining the matching types is sufficient for a stdlib-only integrity check.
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

struct optimum_result
    dose_vector::Vector{Float64}
    iter_num::Int64
    loss_trajectory::Vector{Float64}
end

const ARCHIVE = normpath(joinpath(@__DIR__, "..", "..", "artifacts", "rg-gumbel-softmax-2024-02-27"))
const EXPECTED_SHA256 = Dict(
    "figures/deck/01_rg7112_balance_heatmap_screenshot.png" => "23e85c341cdb12dd7aded09ef87ed4ab261fc9ac72277009505d9e05a2f62d94",
    "figures/deck/02_loss_distribution_screenshot.png" => "adf5b75dbbe949352ef210bc64a9941de2b510dde40ff1fc003f80bffd5dd94b",
    "figures/deck/03_normalized_optimization_trace_screenshot.png" => "786c9e4c3528f9821335dafe34a54472891704464843ca0424afed098b35349f",
    "figures/source/figure1_deck_native.png" => "86548b829df5476c234095785c2a208a37113df6f6360ac74be4e9704799d161",
    "figures/source/figure1_cl2_heatmap.png" => "3b8051824eeecf8a767cea1b9fc1d671892a18773f1a9370fe5f42f0607a75b1",
    "figures/source/figure1_cl2_heatmap.svg" => "ff8f3805d53766352b3935923376a5d37ac9202c56eedc4dbda4f297e5ca53df",
    "figures/source/figure2_native.png" => "4b5c1d768e82d480245c4be3b29a174ea7eeb69cd37f29f491c7eefe099c4889",
    "figures/source/figure2_loss_distribution.html" => "39a5e46744e2ca2cbe24b4725c9b25084f4f4e122797875552f50b6e63f42266",
    "figures/source/figure3_normalized_optimization_trace.png" => "19cd64d9f1666c0bc8820d63cd12884e09ec2f01d30c591f7e3e2f90f9f702af",
    "raw/rg_probmask_2AUCloss_2_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_400patients.jls" => "2a59d33d8c04c3cc572af358e62585397a92cf6c11bd54681c39a19ea2de6899",
    "raw/rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_completion__400.jls" => "07151183ff83d3ab4952ef726ca0f78d072a42cd20c4e24dd1c35c039832eba2",
    "raw/rg_probmask_2AUCloss_ADAM_temp2_lr0.1_2024-02-27_50patients_newoutputs.jls" => "b828f5710bf14bb14deb9f95191be730ec84bacdb479fef4d8992cfd67085a1a",
    "raw/rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-25_completion__50.jls" => "b3eb65a549ccde40df0ec488980b05ce1f6b4be0fee0b50023e2a7996fd79595",
)

archive_path(relative::String) = joinpath(ARCHIVE, split(relative, '/')...)

for (relative, expected) in EXPECTED_SHA256
    actual = bytes2hex(open(sha256, archive_path(relative)))
    @assert actual == expected "SHA-256 mismatch for $relative"
end

raw400_name = "raw/rg_probmask_2AUCloss_2_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_400patients.jls"
checkpoint400_name = "raw/rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_completion__400.jls"
raw50_name = "raw/rg_probmask_2AUCloss_ADAM_temp2_lr0.1_2024-02-27_50patients_newoutputs.jls"
checkpoint50_name = "raw/rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-25_completion__50.jls"

patients400 = deserialize(archive_path(raw400_name))
checkpoint400 = deserialize(archive_path(checkpoint400_name))
patients50 = deserialize(archive_path(raw50_name))
checkpoint50 = deserialize(archive_path(checkpoint50_name))

@assert length(patients400) == 400
@assert all(patient -> patient isa Patient, patients400)
@assert sort([patient.idx for patient in patients400]) == collect(1:400)
@assert all(patient -> length(patient.ode_parameters) == 23, patients400)
@assert all(patient -> length(patient.scaling) == 4, patients400)
@assert all(patient -> length(patient.output_measures) == 18, patients400)
@assert all(patient -> haskey(patient.output_measures, "optimal"), patients400)
@assert all(patient -> length(patient.output_measures["optimal"].doses) == 90, patients400)
@assert all(patient -> size(patient.output_measures["optimal"].trajectory) == (3631, 2), patients400)
@assert all(patient -> all(output -> isfinite(output.loss), values(patient.output_measures)), patients400)

nominal_grid = [
    0.0, 187.68, 375.36, 563.04, 750.72, 938.4, 1126.08,
    1313.76, 1501.44, 1689.12, 1876.8, 2064.48, 2252.16,
    2439.84, 2627.52, 2815.2, 3002.88, 3190.56, 3378.24,
    3565.92, 3753.6,
]
all400_doses = reduce(vcat, (patient.output_measures["optimal"].doses for patient in patients400))
@assert all(dose -> dose in nominal_grid, all400_doses)
@assert sort(unique(all400_doses)) == nominal_grid

@assert length(checkpoint400) == 400
@assert all(result -> result isa optimum_result, checkpoint400)
@assert all(result -> result.iter_num == 100, checkpoint400)
@assert all(result -> isempty(result.loss_trajectory), checkpoint400)
patients400_by_id = Dict(patient.idx => patient for patient in patients400)
for patient_id in 1:400
    archived = patients400_by_id[patient_id].output_measures["optimal"].doses
    @assert checkpoint400[patient_id].dose_vector == archived "400-patient schedule mismatch for patient $patient_id"
end

@assert length(patients50) == 50
@assert all(patient -> patient isa Patient2, patients50)
@assert sort([patient.idx for patient in patients50]) == collect(1:50)
@assert all(patient -> haskey(patient.output_measures, "optimal"), patients50)
@assert all(patient -> length(patient.output_measures["optimal"].doses) == 90, patients50)
all50_doses = reduce(vcat, (patient.output_measures["optimal"].doses for patient in patients50))
@assert all(dose -> dose in nominal_grid, all50_doses)
@assert sort(unique(all50_doses)) == nominal_grid

@assert length(checkpoint50) == 50
@assert all(result -> result isa optimum_result, checkpoint50)
@assert all(result -> result.iter_num == 150, checkpoint50)
@assert all(result -> length(result.loss_trajectory) == 150, checkpoint50)

patients50_by_id = Dict(patient.idx => patient for patient in patients50)
for patient_id in 1:50
    archived = patients50_by_id[patient_id].output_measures["optimal"].doses
    @assert checkpoint50[patient_id].dose_vector == archived "schedule mismatch for patient $patient_id"
end

html = read(archive_path("figures/source/figure2_loss_distribution.html"), String)
@assert occursin("Distribution of loss by Condition", html)

initial_median = median(result.loss_trajectory[1] for result in checkpoint50)
final_median = median(result.loss_trajectory[end] for result in checkpoint50)
hard_output_median = median(patient.output_measures["optimal"].loss for patient in patients50)
above_cap = count(>(3264.0), all50_doses)

println("RG Gumbel-softmax archive validation passed")
println("  SHA-256 files checked: ", length(EXPECTED_SHA256))
println("  patients: 400-patient heatmap run + 50-patient rich run")
println("  dose representation: 90 events x 21 nominal levels")
println("  checkpoint median loss: ", round(initial_median, digits=6), " -> ", round(final_median, digits=6))
println("  hard-output median loss: ", round(hard_output_median, digits=6))
println("  nominal 50-patient decisions above 3264 mg callback cap: ", above_cap, "/", length(all50_doses))
