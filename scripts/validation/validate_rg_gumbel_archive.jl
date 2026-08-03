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
    "figures/source/figure1_loss_heatmap.png" => "93d4d1e1d9013ef4909372b9ae8450362e49341cb1d46348abcef38200ab7071",
    "figures/source/figure1_loss_heatmap.svg" => "9ed71bedf6d3b47ee30c8fbc8926840860d0a013c6812522b3dd99248a7205ba",
    "figures/source/figure2_native.png" => "4b5c1d768e82d480245c4be3b29a174ea7eeb69cd37f29f491c7eefe099c4889",
    "figures/source/figure2_loss_distribution.html" => "39a5e46744e2ca2cbe24b4725c9b25084f4f4e122797875552f50b6e63f42266",
    "figures/source/figure3_normalized_optimization_trace.png" => "19cd64d9f1666c0bc8820d63cd12884e09ec2f01d30c591f7e3e2f90f9f702af",
    "raw/rg_probmask_2AUCloss_2_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_400patients.jls" => "2a59d33d8c04c3cc572af358e62585397a92cf6c11bd54681c39a19ea2de6899",
    "raw/rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-19_completion__400.jls" => "07151183ff83d3ab4952ef726ca0f78d072a42cd20c4e24dd1c35c039832eba2",
    "raw/rg_probmask_2AUCloss_ADAM_temp2_lr0.1_2024-02-27_50patients_newoutputs.jls" => "b828f5710bf14bb14deb9f95191be730ec84bacdb479fef4d8992cfd67085a1a",
    "raw/rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-25_completion__50.jls" => "b3eb65a549ccde40df0ec488980b05ce1f6b4be0fee0b50023e2a7996fd79595",
    "data/panel_a_optimal_dose_schedules.csv" => "680f07afcde6c1f702bc75948b65304e567982fa84ba5f0e4305a90a8c513475",
    "data/panel_b_condition_losses.csv" => "d2c419e3362dce2054caaa6896b3041c7883e1504bad416f54b4f144da1c3daf",
    "data/panel_c_normalized_trajectory.csv" => "ae00d6bcfeeaac144bb2b33a491ff4ddc318dce6d09806533120f8f3ec367e2e",
    "figures/rebuilt/panel_a_optimal_dose_heatmaps.svg" => "106f2a07f38955276afa20c550f5902788b9c1ad2d91961a62ec9f992edc35a8",
    "figures/rebuilt/panel_b_loss_distribution.svg" => "25e54f81b44bf99e09e1cec5c37bf66808425e112002717d7bebf0ea4ef216a0",
    "figures/rebuilt/panel_c_normalized_trajectory.svg" => "8d50dc1e0ee93be96d994e333fe5067680bb999dcc44f13a369f488096bfd108",
    "figures/rebuilt/rg_gumbel_softmax_three_panel.svg" => "095687520d77927337e4a9feebd09897b1a34ab28ce945dcf739923bcc02973c",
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

# Compact figure tables must be exact projections of the archived Julia data.
panel_a_lines = readlines(archive_path("data/panel_a_optimal_dose_schedules.csv"))
@assert panel_a_lines[1] ==
    "patient_id,cl2,optimal_loss,rank_sorted_by_cl2,rank_sorted_by_loss," *
    "dose_event,day,nominal_dose_mg,administered_dose_mg"
@assert length(panel_a_lines) == 36_001
dose_days = reduce(vcat, (collect(start:(start + 17)) for start in 0:28:112))
cl2_order = sortperm(patients400; by=patient -> (patient.ode_parameters[19], patient.idx))
loss_order = sortperm(
    patients400;
    by=patient -> (patient.output_measures["optimal"].loss, patient.idx),
)
cl2_rank = Dict(
    patients400[patient_index].idx => rank
    for (rank, patient_index) in enumerate(cl2_order)
)
loss_rank = Dict(
    patients400[patient_index].idx => rank
    for (rank, patient_index) in enumerate(loss_order)
)
@assert sort(collect(values(cl2_rank))) == collect(1:400)
@assert sort(collect(values(loss_rank))) == collect(1:400)
patients_by_cl2_rank = sort(patients400; by=patient -> cl2_rank[patient.idx])
patients_by_loss_rank = sort(patients400; by=patient -> loss_rank[patient.idx])
@assert issorted([(patient.ode_parameters[19], patient.idx) for patient in patients_by_cl2_rank])
@assert issorted([
    (patient.output_measures["optimal"].loss, patient.idx)
    for patient in patients_by_loss_rank
])
panel_a_counts = zeros(Int, 400)
for line in panel_a_lines[2:end]
    fields = split(line, ',')
    @assert length(fields) == 9
    patient_id = parse(Int, fields[1])
    event = parse(Int, fields[6])
    patient = patients400_by_id[patient_id]
    nominal_dose = parse(Float64, fields[8])
    @assert parse(Float64, fields[2]) == patient.ode_parameters[19]
    @assert parse(Float64, fields[3]) == patient.output_measures["optimal"].loss
    @assert parse(Int, fields[4]) == cl2_rank[patient_id]
    @assert parse(Int, fields[5]) == loss_rank[patient_id]
    @assert parse(Int, fields[7]) == dose_days[event]
    @assert nominal_dose == patient.output_measures["optimal"].doses[event]
    @assert parse(Float64, fields[9]) == min(nominal_dose, 3264.0)
    panel_a_counts[patient_id] += 1
end
@assert all(==(90), panel_a_counts)

panel_b_conditions = [
    "1.0e-5effect", "1.0e-5avg_effect", "0.001effect", "0.001avg_effect",
    "0.1effect", "0.1avg_effect", "0.25effect", "0.25avg_effect",
    "0.5effect", "0.5avg_effect", "0.75effect", "0.75avg_effect",
    "0.9effect", "0.9avg_effect", "0.99999effect", "0.99999avg_effect",
    "random_effect", "none", "random", "random_discrete", "half", "min",
    "optimal", "max",
]
panel_b_lines = readlines(archive_path("data/panel_b_condition_losses.csv"))
@assert panel_b_lines[1] == "patient_id,condition_index,condition,loss_normalized"
@assert length(panel_b_lines) == 1_201
for (row_index, line) in enumerate(panel_b_lines[2:end])
    fields = split(line, ',')
    @assert length(fields) == 4
    expected_patient_id = (row_index - 1) ÷ length(panel_b_conditions) + 1
    expected_condition_index = (row_index - 1) % length(panel_b_conditions) + 1
    condition = panel_b_conditions[expected_condition_index]
    @assert parse(Int, fields[1]) == expected_patient_id
    @assert parse(Int, fields[2]) == expected_condition_index
    @assert fields[3] == condition
    @assert parse(Float64, fields[4]) ==
        patients50_by_id[expected_patient_id].output_measures[condition].loss
end

panel_c_lines = readlines(archive_path("data/panel_c_normalized_trajectory.csv"))
@assert panel_c_lines[1] ==
    "filtered_patient_index,patient_id,iteration,iteration_color_normalized," *
    "drug_auc_normalized,tumor_auc_normalized,loss_normalized"
@assert length(panel_c_lines) == 7_351
for (point_index, line) in enumerate(panel_c_lines[2:end])
    fields = split(line, ',')
    @assert length(fields) == 7
    filtered_patient_index = (point_index - 1) ÷ 150 + 1
    iteration = (point_index - 1) % 150 + 1
    patient_id = filtered_patient_index < 30 ? filtered_patient_index : filtered_patient_index + 1
    drug_auc = parse(Float64, fields[5])
    tumor_auc = parse(Float64, fields[6])
    loss_value = parse(Float64, fields[7])
    @assert parse(Int, fields[1]) == filtered_patient_index
    @assert parse(Int, fields[2]) == patient_id
    @assert parse(Int, fields[3]) == iteration
    @assert parse(Float64, fields[4]) == (iteration - 1) / 149
    @assert drug_auc + tumor_auc == loss_value
    @assert loss_value == checkpoint50[patient_id].loss_trajectory[iteration]
end

vector_svgs = [
    "figures/rebuilt/panel_a_optimal_dose_heatmaps.svg",
    "figures/rebuilt/panel_b_loss_distribution.svg",
    "figures/rebuilt/panel_c_normalized_trajectory.svg",
    "figures/rebuilt/rg_gumbel_softmax_three_panel.svg",
]
for relative in vector_svgs
    svg = read(archive_path(relative), String)
    @assert startswith(svg, "<svg")
    @assert endswith(strip(svg), "</svg>")
    @assert !occursin("<image", lowercase(svg)) "$relative contains an embedded image"
end
composite_svg = read(archive_path("figures/rebuilt/rg_gumbel_softmax_three_panel.svg"), String)
@assert occursin("Comparison loss distribution in virtual patients", composite_svg)
@assert occursin("Normalized optimization trajectory of virtual patients", composite_svg)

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
println("  rebuild tables: 36,000 Panel A + 1,200 Panel B + 7,350 Panel C rows")
println("  checkpoint median loss: ", round(initial_median, digits=6), " -> ", round(final_median, digits=6))
println("  hard-output median loss: ", round(hard_output_median, digits=6))
println("  nominal 50-patient decisions above 3264 mg callback cap: ", above_cap, "/", length(all50_doses))
