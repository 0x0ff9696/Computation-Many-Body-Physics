include("Lattice-library.jl")

function random_spins(lat::Lattice)
    return rand((-1, 1), num_sites(lat))
end

function plot_spins(lat::Lattice{2}, spins::Vector{Int}; title::String="")
    bx, by = Float64[], Float64[]
    for b in lat.bonds
        p1, p2 = lat.positions[b.from], lat.positions[b.to]
        push!(bx, p1[1], p2[1], NaN)
        push!(by, p1[2], p2[2], NaN)
    end

    plt = plot(
        bx, by,
        color=:lightgray, linewidth=1.5, label="",
        aspect_ratio=:equal, grid=false, axis=false, title=title
    )

    up_idx   = findall(==(1), spins)
    down_idx = findall(==(-1), spins)

    scatter!(
        plt,
        [lat.positions[i][1] for i in up_idx],
        [lat.positions[i][2] for i in up_idx],
        color=:crimson, markersize=5, label="σ = +1"
    )
    scatter!(
        plt,
        [lat.positions[i][1] for i in down_idx],
        [lat.positions[i][2] for i in down_idx],
        color=:royalblue, markersize=5, label="σ = -1"
    )

    return plt
end

function Metropolis_Sweep(Lat::Lattice, spin_config::Vector, Temperature::Real, J::Real=1.0)
    N = num_sites(Lat)
    beta = 1/Temperature
    for _ in 1:N
        i = rand(1:N)
        #sum over all neighbors
        nn_sum = 0
        for (j, _) in Lat.neighbors[i]
            nn_sum += spin_config[j]
        end
        delta_E = 2*J*spin_config[i]*nn_sum
        if delta_E <=0 || rand() < exp(-beta *delta_E)
            spin_config[i] = -spin_config[i]
        end
    end
    return spin_config
end

function energy_config(lat::Lattice, spin_config::Vector, J::Real = 1.0)
    N = num_sites(lat)
    total = 0
    for i in 1:N
        for (j, _) in lat.neighbors[i]
            total += spin_config[i] * spin_config[j]
        end
    end
    Energy = -0.5*J * total
    return Energy
end

function plot_ferro_aniferro()
    T = 0.0001
    spin = random_spins(hc)

    spin_fm = Metropolis_Sweep(hc, spin, T, 1)
    i = 1
    while i < 10000
        spin_fm = Metropolis_Sweep(hc, spin_fm, T, 1)
        i += 1
    end

    spin = random_spins(hc)
    spin_afm = Metropolis_Sweep(hc, spin, T, -1)
    j = 1
    while j < 10000
        spin_afm = Metropolis_Sweep(hc, spin_afm, T, -1)
        j += 1
    end

    p1 = plot_spins(hc, spin_fm; title="Ferromagnetic")
    p2 = plot_spins(hc, spin_afm; title="Anti-Ferromagnetic")

    display(plot(p1, p2, layout=(1, 2), size=(900, 400)))
end

function energy_sweep(lat::Lattice, spin_config::Vector,Temp::Real, J::Real, No_Of_Steps::Int)
    Energy = []
    Number = collect(1:No_Of_Steps)
    newww = spin_config
    for i in 1:No_Of_Steps
        push!(Energy, energy_config(lat, spin_config, J))
        newww = Metropolis_Sweep(lat, newww, Temp)
    end
    plots = plot(Number, Energy, Title="Thermalization", xlabel = "No. of Sweeps (log10 scale)", ylabel = "Energy", label="Thermalization", xscale=:log10)
    display(plots)
end

function Magnetization(spin_config::Vector)
    mag = 0
    for i in spin_config
        mag += i
    end
    return mag
end

function avg_E_M(lat::Lattice, spin_config::Vector, Temp::Real, N::Int, J::Real)
    spin = spin_config
    Energy = 0.0
    Energy2 = 0.0
    Mag = 0.0
    Mag2 = 0.0
    Mag4 = 0.0
    for i in 1:500
        spin = Metropolis_Sweep(lat, spin, Temp, J)
    end
    for i in 1:N
        M = Float64(Magnetization(spin))
        E = Float64(energy_config(lat, spin, J))
        Mag += abs(M)
        Mag2 += M^2
        Mag4 += M^4
        Energy += E
        Energy2 += E^2
        spin = Metropolis_Sweep(lat, spin, Temp, J)
    end
    Energy = Energy / N
    Energy2 = Energy2 / N
    Mag = Mag / N
    Mag2 = Mag2 / N
    Mag4 = Mag4 / N
    return (Energy, Energy2, Mag, Mag2, Mag4)
end

function energy_mag_per_spin_plot(lat::Lattice, spin_config::Vector, J::Real)
    Energy = Float64[]
    Mag = Float64[]
    Cv = Float64[]
    Binder = Float64[]
    temp = range(4.0, 0.1, length=300)
    N = num_sites(lat)
    spin = copy(spin_config)
    for i in 1:300
        energy, energy2, mag, mag2, mag4 = avg_E_M(lat, spin, temp[i], 1000, J)
        push!(Energy, energy / N)
        push!(Mag, mag / N)
        push!(Cv, (energy2 - energy^2) / (N * temp[i]^2))
        push!(Binder, 1.0 - mag4 / (3.0 * mag2^2))
    end
    p1 = plot(temp, Energy, title="Energy", legend=false)
    p2 = plot(temp, Mag, title="Magnetization", legend=false)
    p3 = plot(temp, Cv, title="Specific Heat", legend=false)
    p4 = plot(temp, Binder, title="Binder Cumulant", legend=false)
    display(plot(p1, p2, p3, p4, layout=(2, 2)))
end

function finite_size_scaling(J::Real=1.0; n_measure::Int=3000)
    sizes = [5, 10, 15]
    temps = range(4.0, 0.1, length=60)

    p_E  = plot(xlabel="T", ylabel="⟨E⟩ / N",   title="Energy per Spin")
    p_M  = plot(xlabel="T", ylabel="⟨|M|⟩ / N", title="Magnetization per Spin")
    p_Cv = plot(xlabel="T", ylabel="c_V(T)",    title="Specific Heat")

    for L in sizes
        lat = build_lattice(honeycomb_unitcell(), (L, L); periodic=(true, true))
        N = num_sites(lat)
        spin = random_spins(lat)

        Es  = Float64[]
        Ms  = Float64[]
        Cvs = Float64[]

        for T in temps
            energy, energy2, mag, _, _ = avg_E_M(lat, spin, T, n_measure, J)
            push!(Es, energy / N)
            push!(Ms, mag / N)
            push!(Cvs, (energy2 - energy^2) / (N * T^2))
        end

        plot!(p_E,  temps, Es,  label="L = $L", lw=1.5)
        plot!(p_M,  temps, Ms,  label="L = $L", lw=1.5)
        plot!(p_Cv, temps, Cvs, label="L = $L", lw=1.5)
    end

    display(plot(p_E, p_M, p_Cv, layout=(1, 3), size=(1200, 400)))
end

function main()
    finite_size_scaling(1)
end

main()