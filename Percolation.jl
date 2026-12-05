using Random
using Plots

function build_lattice(L::Integer, p::Number)
    M = zeros(Int64, L, L);
    for i = 1:L
        for j = 1:L
            q = rand()
            if q < p  
                M[i, j] = 1
            end
        end
    end
    return M
end

function hoshen_kopeman_alg(M::Matrix)
    R = size(M, 1);
    N = zeros(Int64, R, R)
    count = 1
    for i = 1:R
        for j = 1: R
            if i == 1
                if j == 1
                    if M[i, j] == 1
                        N[i, j] = count
                        count += 1
                    end
                else
                    if M[i, j] == 1
                        if M[i, j-1] == 1
                            N[i, j] = N[i, j-1]
                        else
                            N[i, j] = count
                            count += 1
                        end
                    end
                end
            else
                if j > 1
                    if M[i, j] == 1
                        if M[i-1, j] == 1
                            if M[i, j-1] == 1
                                u = N[i-1, j]
                                l = N[i, j-1]
                                t = min(u, l)
                                N[i, j] = t
                                for k = 1:R
                                    for e = 1:R
                                        if N[k,e] == max(u, l)
                                            N[k, e] = t;
                                        end
                                    end
                                end
                            else
                                N[i, j] = N[i-1, j]
                            end
                        elseif M[i, j-1] == 1
                            N[i, j] = N[i, j-1]
                        
                        else
                            N[i, j] = count
                            count += 1
                        end
                    end
                else
                    if M[i, j] == 1
                        if M[i-1, j] == 1
                            N[i, j] = N[i-1, j]
                        else
                            N[i,j] = count
                            count += 1
                        end
                    end
                end
            end
        end
    end
    return N
end

function cluster_count(label::Matrix)
    t = [0]
    R = size(label, 1)
    for i = 1:R
        for j = 1:R
            if label[i,j] not in t
                push!(t, label[i, j])
            end
        end
    end
    count = length(t) - 1
    return count
end

function max_count_cluster(label::Matrix)
    t = cluster_count(label)
    counts = Dict(l => 0 for l in label if l != 0)
    for rows in label
        for vals in rows
            if vals != 0
                counts[vals] += 1
            end
        end
    end
    return counts[maximum(values(counts))]
end

function bool_cluster(label::Matrix)
    row1 = label[1, :]
    rowL = label[end, :]
    for val in row1
        if val != 0 && val in rowL
            return true
        end
    end
    return false
end

function percolation_prob(N::Int64, L)
    count = 0
    i = 0
    while i < N
        p = rand()
        label = hoshen_kopeman_alg(build_lattice(L, p))
        if bool_cluster(label) == true
            count += 1
        end
        i += 1
    end
    prob = count / N
    return prob
end

function percolating_strength(label::Matrix)
    R = size(label, 1)
    row1 = Set(label[1, :])
    rowL = Set(label[end, :])
    spanning_labels = setdiff(intersect(row1, rowL), [0])
    if isempty(spanning_labels)
        return 0.0
    end
    perc_sites = count(val -> val in spanning_labels, label)
    return perc_sites / (R * R)
end

function avg_cluster_size(label::Matrix)
    row1 = Set(label[1, :])
    rowL = Set(label[end, :])
    spanning = setdiff(intersect(row1, rowL), [0])
    counts = Dict{Int, Int}()
    for val in label
        if val != 0 && !(val in spanning)
            counts[val] = get(counts, val, 0) + 1
        end
    end
    if isempty(counts)
        return 0.0
    end
    sizes = collect(values(counts))
    return sum(sizes .^ 2) / sum(sizes)
end

function run_ensemble(L_vals, p_vals, N::Int)
    perc_prob = Dict{Int, Vector{Float64}}()
    perc_str  = Dict{Int, Vector{Float64}}()
    avg_cluster_sizes = Dict{Int, Vector{Float64}}()

    for L in L_vals
        probs = Float64[]
        strs  = Float64[]
        avgs  = Float64[]
        for p in p_vals
            n_perc  = 0
            sum_str = 0.0
            sum_avg = 0.0
            for _ in 1:N
                M = build_lattice(L, p)
                labels = hoshen_kopeman_alg(M)
                if bool_cluster(labels)
                    n_perc += 1
                    sum_str += percolating_strength(labels)
                end
                sum_avg += avg_cluster_size(labels)
            end
            push!(probs, n_perc / N)
            push!(strs, sum_str / N)
            push!(avgs, sum_avg / N)
        end
        perc_prob[L] = probs
        perc_str[L]  = strs
        avg_cluster_sizes[L] = avgs
    end
    return perc_prob, perc_str, avg_cluster_sizes
end

function main()
    L_vals = [10, 20, 40]         
    p_vals = collect(0.3:0.01:0.9)
    N = 1000

    perc_prob, perc_str, avg_cluster_sizes = run_ensemble(L_vals, p_vals, N)

    p1 = plot(xlabel="p", ylabel="Percolation Probability", legend=:topleft)
    for L in L_vals
        plot!(p1, p_vals, perc_prob[L], label="L = $L", marker=:circle, ms=2)
    end

    p2 = plot(xlabel="p", ylabel="Cluster Strength", legend=:topleft)
    for L in L_vals
        plot!(p2, p_vals, perc_str[L], label="L = $L", marker=:circle, ms=2)
    end

    p3 = plot(xlabel="p", ylabel="Avg Cluster Size", legend=:topleft)
    for L in L_vals
        plot!(p3, p_vals, avg_cluster_sizes[L], label="L = $L", marker=:circle, ms=2)
    end

    display(plot(p1, p2, p3, layout=(1, 3), size=(1200, 400)))
end
main()