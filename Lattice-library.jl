using Markdown
using Plots

md"""
lattice in 3d is defined by
3 translational vectors a1, a2, a3
such that arrangement of atoms look the same when viewed from the point r as viewed from every point r' translated by an integral multiple of the a's
$ \prime{r} = r + u_1 a_1 + u_2 a_2 + u_3 a_3 $
The set of points $\prime{r}$ defines lattice

essential components - spatial dimension, lattice vectors, basis vectors, system size(no. of unit cell along each lattice vector), Boundary condition, sites, Bonds
"""

struct UnitCellBond{D}
    from_sub::Int
    to_sub::Int
    offset::NTuple{D, Int}
    label::Int
end

struct UnitCell{D}
    lattice_vectors::NTuple{D, NTuple{D, Float64}}
    basis::Vector{NTuple{D, Float64}}
    bonds::Vector{UnitCellBond{D}}
end

struct Bond
    from::Int
    to::Int
    label::Int
end

Bond(from::Int, to::Int) = Bond(from, to, 1)

struct Lattice{D}
    #unit cell and geometry
    unitcell::UnitCell{D}
    extent::NTuple{D, Int}
    Boundary::NTuple{D, Bool}

    #sites and connectivity
    positions::Vector{NTuple{D, Float64}} #r_i for each i site
    sublattice::Vector{Int} #basis index k for each i site
    bonds::Vector{Bond} #all connected pairs
    neighbors::Vector{Vector{Tuple{Int, Int}}} #(neighbour site, bond_label)
end

num_sites(lat::Lattice) = length(lat.positions)
position(lat::Lattice, i::Int) = lat.positions[i]
neighbors(lat::Lattice, i::Int) = lat.neighbors[i]
bonds(lat::Lattice) = lat.bonds

#empty lattice constructor
function Lattice(
    uc::UnitCell{D},
    extent::NTuple{D, Int},
    periodic::NTuple{D, Bool}
) where {D}
    return Lattice{D}(
        uc, extent, periodic,
        NTuple{D, Float64}[], Int[], Bond[], Vector{Tuple{Int, Int}}[]
    )
end

#sub - basis index
function add_site(Lat::Lattice{D}, posn::NTuple{D, Float64}, sub::Int=1) where {D}
    push!(Lat.positions, posn)
    push!(Lat.sublattice, sub)
    push!(Lat.neighbors, Tuple{Int, Int}[])
    return length(Lat.positions) #returns new index of the site
end

function add_connection(Lat::Lattice, from::Int, to::Int, label::Int=1)
    if from == to || any(nb -> nb[1] == to && nb[2] == label, Lat.neighbors[from])
        return nothing
    end
    push!(Lat.bonds, Bond(from, to, label))
    push!(Lat.neighbors[from], (to, label))
    push!(Lat.neighbors[to], (from, label))
    return nothing
end

function build_lattice(uc::UnitCell{D}, extent::NTuple{D, Int}; periodic::NTuple{D, Bool}=ntuple(_ -> false, D)) where {D}
    lat = Lattice(uc, extent, periodic)
    n_basis = length(uc.basis)
    site_idx = Array{Int, D + 1}(undef, extent..., n_basis)

    #posn
    for cell in CartesianIndices(extent)
        R = ntuple(d -> sum((cell[k] - 1) * uc.lattice_vectors[k][d] for k in 1:D), D) # Origin Vector $\mathbf{R} = \sum_{k=1}^{D} (n_k - 1)\,\mathbf{a}_k$ to the unit cell
        for b in 1:n_basis
            pos = ntuple(d -> R[d] + uc.basis[b][d], D)
            site_idx[cell, b] = add_site(lat, pos, b)
        end
    end

    #bonds
    for cell in CartesianIndices(extent)
        for ub in uc.bonds
            i = site_idx[cell, ub.from_sub]
            valid = true
            target_coords = ntuple(D) do d
                c = cell[d] + ub.offset[d]
                if 1 <= c <= extent[d]
                    return c
                elseif periodic[d]
                    return mod1(c, extent[d])
                else
                    valid = false
                    return 1
                end
            end

            if valid
                j = site_idx[target_coords..., ub.to_sub]
                add_connection(lat, i, j, ub.label)
            end
        end
    end

    return lat
end

function plot_lattice(lat::Lattice{2}; show_indices::Bool=false)
    colors = [:crimson, :royalblue, :forestgreen, :darkorange, :purple]
    labels = sort(unique(b.label for b in lat.bonds))

    plt = plot(aspect_ratio=:equal, grid=false, axis=false)

    for lbl in labels
        bx, by = Float64[], Float64[]
        for b in lat.bonds
            if b.label == lbl
                p1, p2 = lat.positions[b.from], lat.positions[b.to]
                push!(bx, p1[1], p2[1], NaN)
                push!(by, p1[2], p2[2], NaN)
            end
        end
        c = colors[mod1(lbl, length(colors))]
        plot!(plt, bx, by, color=c, linewidth=2.0, label="bond $lbl")
    end

    sx = [p[1] for p in lat.positions]
    sy = [p[2] for p in lat.positions]
    scatter!(plt, sx, sy, color=:black, markersize=4, label="")

    if show_indices
        for (i, p) in enumerate(lat.positions)
            annotate!(plt, p[1] + 0.06, p[2] + 0.06, text(string(i), 7, :black))
        end
    end

    return plt
end

function honeycomb_unitcell()
    a1 = (1.0, 0.0)
    a2 = (0.5, sqrt(3)/2)
    basis = [
        (0.0, 0.0),                     
        (0.5, 1 / (2 * sqrt(3)))        
    ]
    # Labels 1, 2, 3 corresponds to Kitaev x, y, z bonds
    bonds = [
        UnitCellBond(1, 2, (0,  0), 1), # z-bond (intra cell)
        UnitCellBond(1, 2, (-1, 0), 2), # x-bond
        UnitCellBond(1, 2, (0, -1), 3), # y-bond
    ]
    return UnitCell((a1, a2), basis, bonds)
end

function square_unitcell()
    a1 = (1.0, 0.0)
    a2 = (0.0, 1.0)
    basis = [(0.0, 0.0)]
    bonds = [
        UnitCellBond(1, 1, (1, 0), 1),  # x bond
        UnitCellBond(1, 1, (0, 1), 2),  # y bond
    ]
    return UnitCell((a1, a2), basis, bonds)
end

hc = build_lattice(honeycomb_unitcell(), (10, 10); periodic=(false, false))
display(plot_lattice(hc))