using Serialization
using SHA

# Minimal schema needed to deserialize the historical optimizer checkpoint.
# The checkpoint was serialized from Main, so the type name and fields must
# match even though this recovery does not otherwise depend on model code.
struct optimum_result
    dose_vector::Vector{Float64}
    iter_num::Int64
    loss_trajectory::Vector{Float64}
end

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const ARCHIVE = joinpath(REPO_ROOT, "artifacts", "rg-gumbel-softmax-2024-02-27")
const DEFAULT_OUTPUT = joinpath(ARCHIVE, "data", "panel_c_normalized_trajectory.csv")
const DEFAULT_CHECKPOINT = joinpath(
    ARCHIVE,
    "raw",
    "rg_probmask_test_ADAM_finitediff_temp2_lr0.1_2024-02-25_completion__50.jls",
)

function usage()
    println(stderr, "Usage:")
    println(
        stderr,
        "  julia --startup-file=no scripts/recovery/recover_panel_c_trajectory.jl " *
        "<surviving-plotly-html> [output-csv] [checkpoint-jls]",
    )
end

"""
Extract singleton x/y arrays from the historical Plotly document without ever
loading its roughly 2 GB JSON payload into memory.

Plots.jl emitted one scatter trace per point and repeated the complete hover
label vector inside every trace. Each trace's x and y array nevertheless holds
only one number, on the line immediately after its key.
"""
function extract_xy(path::String)
    x = Float64[]
    y = Float64[]
    pending::Union{Nothing,Symbol} = nothing

    open(path, "r") do io
        for line in eachline(io)
            value = strip(line)
            if pending !== nothing
                startswith(value, "]") && error("empty $(pending) array in $path")
                parsed = parse(Float64, rstrip(value, ','))
                push!(pending === :x ? x : y, parsed)
                pending = nothing
            elseif value == "\"x\": ["
                pending = :x
            elseif value == "\"y\": ["
                pending = :y
            end
        end
    end

    pending === nothing || error("unterminated $(pending) array in $path")
    length(x) == length(y) || error("x/y count mismatch: $(length(x)) != $(length(y))")
    return x, y
end

"""Find the omitted patient by exact agreement with checkpoint loss traces."""
function recover_patient_ids(x::Vector{Float64}, y::Vector{Float64}, checkpoint)
    patient_count = length(checkpoint)
    iteration_counts = unique(result.iter_num for result in checkpoint)
    length(iteration_counts) == 1 || error("checkpoint iteration counts are inconsistent")
    iterations = only(iteration_counts)
    all(result -> length(result.loss_trajectory) == iterations, checkpoint) ||
        error("checkpoint loss trajectory lengths are inconsistent")

    filtered_count, remainder = divrem(length(x), iterations)
    remainder == 0 || error("point count $(length(x)) is not divisible by $iterations iterations")
    filtered_count == patient_count - 1 ||
        error("expected one filtered patient, got $filtered_count trajectories for $patient_count patients")

    exact_candidates = Tuple{Int,Vector{Int}}[]
    for excluded_patient in 1:patient_count
        patient_ids = [id for id in 1:patient_count if id != excluded_patient]
        exact = true
        for filtered_index in 1:filtered_count, iteration in 1:iterations
            point_index = (filtered_index - 1) * iterations + iteration
            patient_id = patient_ids[filtered_index]
            if x[point_index] + y[point_index] != checkpoint[patient_id].loss_trajectory[iteration]
                exact = false
                break
            end
        end
        exact && push!(exact_candidates, (excluded_patient, patient_ids))
    end

    length(exact_candidates) == 1 ||
        error("expected one exact patient mapping; found $(length(exact_candidates))")
    excluded_patient, patient_ids = only(exact_candidates)
    return patient_ids, excluded_patient, iterations
end

function write_csv(
    path::String,
    x::Vector{Float64},
    y::Vector{Float64},
    patient_ids::Vector{Int},
    iterations::Int,
)
    mkpath(dirname(path))
    open(path, "w") do io
        println(
            io,
            "filtered_patient_index,patient_id,iteration,iteration_color_normalized," *
            "drug_auc_normalized,tumor_auc_normalized,loss_normalized",
        )
        for (filtered_index, patient_id) in enumerate(patient_ids), iteration in 1:iterations
            point_index = (filtered_index - 1) * iterations + iteration
            iteration_color = (iteration - 1) / (iterations - 1)
            drug = x[point_index]
            tumor = y[point_index]
            println(
                io,
                filtered_index, ',', patient_id, ',', iteration, ',', iteration_color, ',',
                drug, ',', tumor, ',', drug + tumor,
            )
        end
    end
end

if isempty(ARGS) || ARGS[1] in ("-h", "--help")
    usage()
    exit(isempty(ARGS) ? 2 : 0)
end

html_path = abspath(ARGS[1])
output_path = abspath(length(ARGS) >= 2 ? ARGS[2] : DEFAULT_OUTPUT)
checkpoint_path = abspath(length(ARGS) >= 3 ? ARGS[3] : DEFAULT_CHECKPOINT)

isfile(html_path) || error("Plotly HTML not found: $html_path")
isfile(checkpoint_path) || error("checkpoint not found: $checkpoint_path")

x, y = extract_xy(html_path)

# Plots.jl appended a final colorbar-support trace that duplicates point 1.
length(x) > 1 || error("no trajectory data found")
(x[end], y[end]) == (x[1], y[1]) ||
    error("expected the last Plotly trace to duplicate the first point")
pop!(x)
pop!(y)

checkpoint = deserialize(checkpoint_path)
all(result -> result isa optimum_result, checkpoint) || error("unexpected checkpoint schema")
patient_ids, excluded_patient, iterations = recover_patient_ids(x, y, checkpoint)

write_csv(output_path, x, y, patient_ids, iterations)

csv_sha256 = bytes2hex(open(sha256, output_path))
html_sha256 = bytes2hex(open(sha256, html_path))
checkpoint_sha256 = bytes2hex(open(sha256, checkpoint_path))

println("Recovered panel C trajectory")
println("  points: ", length(x), " (", length(patient_ids), " patients x ", iterations, " iterations)")
println("  excluded original patient: ", excluded_patient)
println("  x/drug range: ", extrema(x))
println("  y/tumor range: ", extrema(y))
println("  exact checkpoint loss matches: ", length(x), "/", length(x))
println("  source HTML SHA-256: ", html_sha256)
println("  checkpoint SHA-256: ", checkpoint_sha256)
println("  output CSV SHA-256: ", csv_sha256)
println("  output: ", output_path)
