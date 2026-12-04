# Project Zephyr
#
# Copyright 2024-2026, Christopher A. Lupp
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This work has been cleared for public release, distribution unlimited, case
# number: AFRL-2026-2198.
#
# The views expressed are those of the authors and do not reflect the
# official guidance or position of the United States Government, the
# Department of Defense or of the United States Air Force.
#
# Statement from DoD: The Appearance of external hyperlinks does not
# constitute endorsement by the United States Department of Defense (DoD) of
# the linked websites, of the information, products, or services contained
# therein. The DoD does not exercise any editorial, security, or other
# control over the information you may find at these locations.

# VortexLattice.jl adapter for the solver comparison.
#
# Function sample: build the grid from the planform (wing_to_grid), allocate a
# System, steady_analysis!, body_forces and far_field_drag.
# Gradient sample: ForwardDiff.jacobian of [CL, CDi] with respect to alpha and
# the planform parameters of both defining sections (xle, yle, zle, chord,
# twist), i.e. VortexLattice.jl's documented route to design derivatives.

using VortexLattice, ForwardDiff, JSON, LinearAlgebra, Statistics

LinearAlgebra.BLAS.set_num_threads(1)
const CFG = JSON.parsefile(joinpath(@__DIR__, "..", "config.json"))
const W, R, F, T = CFG["wing"], CFG["reference"], CFG["flight"], CFG["timing"]

function coefficients(x, nc, ns)
    # x = [alpha(rad); xle(2); yle(2); zle(2); chord(2); theta(2) (rad)]
    alpha = x[1]
    xle, yle, zle, chord, theta = x[2:3], x[4:5], x[6:7], x[8:9], x[10:11]
    phi = zeros(eltype(x), 2)
    fc = fill(xc -> 0, 2)
    grid, ratio = wing_to_grid(xle, yle, zle, chord, theta, phi, ns, nc;
                               fc = fc, spacing_s = Uniform(), spacing_c = Uniform(),
                               mirror = true)
    ref = Reference(R["area"], R["chord"], R["span"], [0.0, 0.0, 0.0], F["velocity"])
    fs = Freestream(F["velocity"], alpha, 0.0, zeros(3))
    system = System([grid]; ratios = [ratio])
    steady_analysis!(system, ref, fs; symmetric = [false], derivatives = false)
    CF, CM = body_forces(system; frame = Wind())
    CDiff = far_field_drag(system)
    return [CF[3], CF[1], CDiff]
end

function x0()
    s = W["semispan"]
    [deg2rad(F["alpha_deg"]), 0.0, s * tand(W["le_sweep_deg"]), 0.0, s, 0.0, 0.0,
     W["root_chord"], W["tip_chord"], 0.0, 0.0]
end

function timed(f)
    t0 = time_ns()
    result = f()   # warm-up (includes compilation)
    warm = (time_ns() - t0) / 1e9
    single = warm > T["single_sample_seconds"]
    times = Float64[]
    start = time()
    while isempty(times) || (!single && (length(times) < T["min_repeats"] ||
          (length(times) < T["max_repeats"] && time() - start < T["target_seconds"])))
        t0 = time_ns()
        result = f()
        push!(times, (time_ns() - t0) / 1e9)
    end
    result, times
end

records = []
for kind in ("function", "gradient")
    for (nc, ns) in CFG["lattices"]
        2nc * ns > parse(Int, get(ENV, "MAX_PANELS", "100000000")) && break
        x = x0()
        rec = Dict{String,Any}("nc" => nc, "ns" => ns, "panels" => 2nc * ns, "kind" => kind)
        try
            if kind == "function"
                c, times = timed(() -> coefficients(x, nc, ns))
            else
                f = y -> coefficients(y, nc, ns)[1:2]
                jac, times = timed(() -> ForwardDiff.jacobian(f, x))
                c = coefficients(x, nc, ns)
                rec["gradients"] = Dict(
                    "dCL/dalpha" => Dict("n" => 1, "first" => jac[1, 1]),
                    "dCDi/dalpha" => Dict("n" => 1, "first" => jac[2, 1]),
                    "dCL/dgeom" => Dict("n" => 10, "norm" => norm(jac[1, 2:end])),
                    "dCDi/dgeom" => Dict("n" => 10, "norm" => norm(jac[2, 2:end])))
            end
            rec["CL"], rec["CDi"], rec["CDi_ff"] = c
            rec["times"] = times
            rec["median"] = median(times)
        catch err
            rec["error"] = sprint(showerror, err)[1:min(end, 300)]
        end
        push!(records, rec)
        println(JSON.json(filter(p -> p.first != "times", rec)))
        flush(stdout)
        (haskey(rec, "error") || rec["times"][1] > T["stop_ladder_seconds"]) && break
    end
end

out = Dict("code" => "vortexlattice",
           "version" => "VortexLattice.jl $(pkgversion(VortexLattice)), Julia $(VERSION)",
           "notes" => "In-process; panels rebuilt from the planform each sample. " *
                      "Gradients by ForwardDiff w.r.t. alpha and 10 planform parameters.",
           "config" => CFG, "records" => records)
open(joinpath(@__DIR__, "..", "results", "vortexlattice.json"), "w") do io
    JSON.print(io, out, 1)
end
