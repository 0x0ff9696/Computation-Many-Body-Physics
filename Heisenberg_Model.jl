using Plots
using Random
using Distributions 
using LinearAlgebra
include("Lattice-library.jl")

function sample_direct(N::Int)
    θ = π .* rand(N)
    ϕ = 2π .* rand(N)
    x = sin.(θ) .* cos.(ϕ)
    y = sin.(θ) .* sin.(ϕ)
    z = cos.(θ)
    return x, y, z
end

function sample_uniform(N::Int)
    z = 2.0 .* rand(N) .- 1.0
    ϕ = 2π .* rand(N)          
    r_xy = sqrt.(1.0 .- z.^2)
    x = r_xy .* cos.(ϕ)
    y = r_xy .* sin.(ϕ)
    return x, y, z
end

function sphere_sampling(N::Int=3000)
    x1, y1, z1 = sample_direct(N)
    x2, y2, z2 = sample_uniform(N)

    p1 = scatter(
        x1, y1, z1;
        markersize=1.5, markerstrokewidth=0, alpha=0.6,
        xlabel="x", ylabel="y", zlabel="z",
        title="Direct: θ ∈ [0, π], ϕ ∈ [0, 2π]",
        legend=false, aspect_ratio=:equal
    )

    p2 = scatter(
        x2, y2, z2;
        markersize=1.5, markerstrokewidth=0, alpha=0.6,
        xlabel="x", ylabel="y", zlabel="z",
        title="Uniform: z ∈ [-1, 1], ϕ ∈ [0, 2π]",
        legend=false, aspect_ratio=:equal
    )

    display(plot(p1, p2, layout=(1, 2), size=(900, 450)))
end


function random_spins_xyz(lat::Lattice)
    return [random_unit_spin() for _ in 1:num_sites(lat)]
end

function random_unit_spin()
    z = 2.0 * rand() - 1.0
    ϕ = 2π * rand()
    r = sqrt(1.0 - z^2)
    return [r * cos(ϕ), r * sin(ϕ), z]
end

function Metropolis_Sweep(Lat::Lattice, spin_config::Vector, Temperature::Real, J::Real=1.0)
    N = num_sites(Lat)
    β = 1/Temperature
    for _ in 1:N
        i = rand(1:N)
        #sum over all neighbors
        nn_sum = zeros(3)
        for (j, _) in Lat.neighbors[i]
            nn_sum .+= spin_config[j]
        end
        new_spin = random_unit_spin()
        ΔE = J * dot(new_spin - spin_config[i], nn_sum)
        if ΔE <=0 || rand() < exp(-β * ΔE)
            spin_config[i] = new_spin
        end
    end
    return spin_config
end

function energy_config(lat::Lattice, spin_config::Vector, J::Real = 1.0)
    N = num_sites(lat)
    total = 0
    for i in 1:N
        for (j, _) in lat.neighbors[i]
            total += spin_config[i] ⋅ spin_config[j]
        end
    end
    Energy = 0.5* J * total
    return Energy
end

function energy_sweep(lat::Lattice, spin_config::Vector,Temp::Real, J::Real, No_Of_Steps::Int)
    Energy = []
    Number = collect(1:No_Of_Steps)
    newww = spin_config
    for i in 1:No_Of_Steps
        push!(Energy, energy_config(lat, spin_config, J))
        newww = Metropolis_Sweep(lat, newww, Temp, J)
    end
    plots = plot(Number, Energy, Title="Thermalization", xlabel = "No. of Sweeps (log10 scale)", ylabel = "Energy", label="Thermalization", xscale=:log10)
    display(plots)
end

energy_sweep(hc, random_spins_xyz(hc), 0.1, 1, 100)