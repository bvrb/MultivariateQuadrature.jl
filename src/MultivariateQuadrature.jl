module MultivariateQuadrature

using LinearAlgebra

export quad, mvquad

"""
    quad(f, rule, N)

Compute the integral of the 1D function ``f``` using an `N`-point quadrature rule `rule`. 
"""
function quad(f, rule, N)
    x, w = rule(N)
    return dot(w, f.(x))
end

"""
    mvquad(f, rules, Ns)

Compute the integral of the multivariate function ``f``` using a tensor grid quadrature rule. 

The individual quadrature rules for each dimension are given in the collection `rules`, while the number of nodes in each dimension is contained in the collection `Ns`.
"""
function mvquad(f, rules, Ns)
    @show rules, Ns
    # Collect all nodes and weights of the individual quadrature rules
    xs = [zeros(N) for N in Ns]
    ws = [zeros(N) for N in Ns]
    for i in eachindex(rules)
        x, w = rules[i](Ns[i])
        xs[i] = x
        ws[i] = w
    end

    # Generate multidimensional weights and function values
    W = map(prod, Iterators.product(ws...))
    F = map(f, Iterators.product(xs...))

    # For reference, a more explict 2D version would be:
    #W = (ws[1][i]*ws[2][j] for i in 1:Ns[1], j in 1:Ns[2])
    #F = (f((xs[1][i], xs[2][j])) for i in 1:Ns[1], j in 1:Ns[2])

    return dot(W, F)
end

#"""
#    mvquad(f, rules, atol=0.0, rtol=1e-8, Nmax=1e8)
#
#Progressively add more nodes in the direction of largest error, until either the desired relative or absolute tolerances `rtol` or `atol` are reached or `Nmax` iterations are reached. 
#
#Currently still experimental.
#"""
#function mvquad(f, rules, rtol, atol, Nmax=1e8)
#    
#    # Start with a single node in all dimensions
#    ndims = length(rules)
#    Ns = ones(Int64, ndims)
#    result = mvquad(f, rules, Ns)
#    results_new = zeros(ndims)
#    relerr = 0.0
#
#    # Progressively add more nodes in the direction of largest error increase, until either the desired relative tolerance or Nmax iterations are reached 
#    # Note: this version does not reuse nodes from previous iterations
#    for i in 1:Nmax
#        for j in 1:ndims
#            Ns_new = copy(Ns)
#            Ns_new[j] += 1
#            results_new[j] = mvquad(f, rules, Ns_new)
#        end
#        relerrs = abs.((results_new .- result) ./ result)
#        abserrs = abs.((results_new .- result))
#        relerr_diffs = abs.(relerr .- relerrs)
#        indmax = argmax(relerr_diffs)
#        result = results_new[indmax]
#        if relerrs[indmax] < rtol || abserrs[indmax] < atol 
#            return result
#        end
#        Ns[indmax] += 1
#        relerr = relerrs[indmax]
#    end
#    return result
#end
#
end # module