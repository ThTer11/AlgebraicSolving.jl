# various helper functions

# initialization and memory management

function new_basis(basis_size, syz_size,
                   input_length, ::Val{N};
                   use_canonical_mdd::Bool=false, mod_ord::Symbol=:POT,
                   collect_canonical_stats::Bool=false) where N

    sigs = Vector{Sig{N}}(undef, basis_size)
    sigmasks = Vector{MaskSig}(undef, basis_size)
    sigratios = Vector{Monomial{N}}(undef, basis_size)
    # Only DPOT searches this rewrite tree.
    rewrite_nodes = Vector{Vector{Int}}(undef, mod_ord == :DPOT ? basis_size+1 : 0)
    if !isempty(rewrite_nodes)
        rewrite_nodes[1] = [-1, -1]
    end
    lm_masks = Vector{DivMask}(undef, basis_size)
    koszul_diagram = EMPTY_DIAGRAM
    lm_diagram = EMPTY_DIAGRAM
    hashstate = new_hashstate()
    canonical_mdd = if use_canonical_mdd && mod_ord == :POT
        stats = collect_canonical_stats ? CanonicalMDDStats(0, 0, 0, 0) : nothing
        CanonicalMDDState(
            fill(EMPTY_INDEXED_DIAGRAM, input_length),
            Union{Nothing, IndexedHashState}[new_indexed_hashstate() for _ in 1:input_length],
            Dict{Int, IndexedDiagram}(),
            zeros(Int, basis_size),
            Int[],
            stats,
        )
    else
        nothing
    end
    monomials = Vector{Vector{MonIdx}}(undef, basis_size)
    coeffs = Vector{Vector{Coeff}}(undef, basis_size)
    is_red = Vector{Bool}(undef, basis_size)
    mod_rep_known = Vector{Vector{Bool}}(undef, basis_size)
    mod_reps = Vector{Vector{Polynomial}}(undef, basis_size)
    syz_sigs = Vector{Monomial{N}}(undef, syz_size)
    syz_masks = Vector{MaskSig}(undef, syz_size)
    basis = Basis(sigs, sigmasks, sigratios, rewrite_nodes,
                  lm_masks, lm_diagram, koszul_diagram, hashstate,
                  canonical_mdd,
                  monomials, coeffs, is_red,
                  mod_rep_known, mod_reps,
                  syz_sigs, syz_masks, Exp[],
                  input_length,
                  init_basis_size, 0, input_length,
                  input_length + 1, 0,
                  init_syz_size)

    return basis
end

function make_room_new_input_el!(basis::Basis,
                                 pairset::Pairset,
                                 tr::Tracer)

    # this whole block just shifts the basis to the right
    # to make room for new input elements
    @inbounds if basis.input_size <= basis.input_load
        basis.input_size *= 2
        
        shift = basis.input_size
        old_offset = basis.basis_offset
        basis.basis_offset += shift
        basis.basis_load += shift
        resize_basis!(basis)
        canonical = basis.canonical_mdd

        if tr.load + shift >= tr.size
            tr.size *= 2
            resize!(tr.basis_ind_to_mat, tr.size)
        end

        if !isempty(basis.rewrite_nodes)
            for i in 1:basis.input_load
                if basis.rewrite_nodes[i+1][1] >= 0
                    basis.rewrite_nodes[i+1][3] += shift
                end
            end
        end

        for i in basis.basis_load:-1:basis.basis_offset
            basis.sigs[i] = basis.sigs[i-shift]
            basis.sigmasks[i] = basis.sigmasks[i-shift]
            basis.sigratios[i] = basis.sigratios[i-shift]
            basis.lm_masks[i] = basis.lm_masks[i-shift]
            basis.monomials[i] = basis.monomials[i-shift]
            basis.coefficients[i] = basis.coefficients[i-shift]
            basis.is_red[i] = basis.is_red[i-shift]
            basis.mod_rep_known[i] = basis.mod_rep_known[i-shift]
            basis.mod_reps[i] = basis.mod_reps[i-shift]
            canonical === nothing || move_canonical_id!(canonical, i-shift, i)

            if !isempty(basis.rewrite_nodes)
                rnodes = basis.rewrite_nodes[i-shift+1]
                if rnodes[2] >= old_offset + 1
                    rnodes[2] += shift
                end
                for j in 3:3+rnodes[1]
                    rnodes[j] += shift
                end
                basis.rewrite_nodes[i+1] = rnodes
            end
        end

        # adjust tracer
        shift_tracer!(tr, shift, old_offset, basis)

        # adjust pairset
        for i in 1:pairset.load
            p = pairset.elems[i]
            if p.top_index >= old_offset
                pairset.elems[i].top_index += shift
            end
            if p.bot_index >= old_offset
                pairset.elems[i].bot_index += shift
            end
        end
    end
end

@inline function compute_shift(i::Int, to_del::Vector{Int})
    idx = findlast(j -> j <= i, to_del)
    if isnothing(idx)
        return 0
    elseif to_del[idx] == i
        return -1
    else
        return idx
    end
end

function garbage_collect!(basis::Basis{N},
                          pairset::Pairset{N},
                          tr::Tracer,
                          del_indices::Vector{Int}) where N

    isempty(del_indices) && return

    canonical = basis.canonical_mdd
    to_del_ps = Int[]
    @inbounds for i in 1:pairset.load
        p = pairset.elems[i]
        pti = p.top_index
        pbi = p.bot_index
        if basis.is_red[pti] || (!iszero(pbi) && basis.is_red[pbi])
            push!(to_del_ps, i)
            continue
        end
        shc = compute_shift(pti, del_indices)
        if shc == -1
            push!(to_del_ps, i)
            continue
        end
        p.top_index = pti - shc
        if !iszero(pbi)
            shc = compute_shift(pbi, del_indices)
            if shc == -1
                push!(to_del_ps, i)
                continue
            end
            p.bot_index = pbi - shc
        end
    end
    
    j = 1
    @inbounds for i in 1:pairset.load
        if j <= length(to_del_ps) && i == to_del_ps[j]
            j += 1
            continue
        end
        shift = j-1
        pairset.elems[i-shift] = pairset.elems[i]
    end
    pairset.load -= length(to_del_ps)
    
    j = 1
    @inbounds for i in basis.basis_offset:basis.basis_load
        if j <= length(del_indices) && i == del_indices[j]
            if canonical !== nothing
                invalidate_canonical_mdd!(canonical, index(basis.sigs[i]))
                id = canonical.basis_ids[i]
                canonical.slot_of_id[id] = 0
                canonical.basis_ids[i] = 0
            end
            j += 1
            continue
        end
        shift = j-1
        basis.sigs[i-shift] = basis.sigs[i]
        basis.sigmasks[i-shift] = basis.sigmasks[i]
        basis.sigratios[i-shift] = basis.sigratios[i]
        basis.lm_masks[i-shift] = basis.lm_masks[i]
        basis.monomials[i-shift] = basis.monomials[i]
        basis.coefficients[i-shift] = basis.coefficients[i]
        basis.is_red[i-shift] = basis.is_red[i]
        basis.mod_rep_known[i-shift] = basis.mod_rep_known[i]
        basis.mod_reps[i-shift] = basis.mod_reps[i]
        if canonical !== nothing && shift != 0
            move_canonical_id!(canonical, i, i-shift)
        end

        # adjust tracer
        if typeof(tr) == SigTracer
            tr.basis_ind_to_mat[i-shift] = tr.basis_ind_to_mat[i]
        end
    end
    
    basis.basis_load -= length(del_indices)
    
    @inbounds if typeof(tr) == SigTracer
        for mat in tr.mats
            for row_ind in eachindex(mat.rows)
                sg, rewr_ind, is_piv = mat.rows[row_ind]
                shc = compute_shift(rewr_ind, del_indices)
                mat.rows[row_ind] = (sg, shc != -1 ? rewr_ind-shc : 0, is_piv)
            end
            for r_ind in keys(mat.is_basis_row)
                b_ind = mat.is_basis_row[r_ind]
                shc = compute_shift(b_ind, del_indices)
                mat.is_basis_row[r_ind] = shc != -1 ? b_ind-shc : 0
            end
        end
    end

    return nothing
end

function resize_basis!(basis::Basis)
    if basis.basis_load >= basis.basis_size
        basis.basis_size *= 2
        resize!(basis.sigs, basis.basis_size)
        resize!(basis.sigmasks, basis.basis_size)
        resize!(basis.sigratios, basis.basis_size)
        isempty(basis.rewrite_nodes) || resize!(basis.rewrite_nodes, basis.basis_size+1)
        resize!(basis.lm_masks, basis.basis_size)
        resize!(basis.monomials, basis.basis_size)
        resize!(basis.coefficients, basis.basis_size)
        resize!(basis.is_red, basis.basis_size)
        resize!(basis.mod_rep_known, basis.basis_size)
        resize!(basis.mod_reps, basis.basis_size)
        canonical = basis.canonical_mdd
        if canonical !== nothing
            first_new_slot = length(canonical.basis_ids) + 1
            resize!(canonical.basis_ids, basis.basis_size)
            fill!(view(canonical.basis_ids, first_new_slot:basis.basis_size), 0)
        end
    end
end

function resize_syz!(basis::Basis)
    if basis.syz_load >= basis.syz_size
        basis.syz_size *= 2
        resize!(basis.syz_sigs, basis.syz_size)
        resize!(basis.syz_masks, basis.syz_size)
    end
end

function init_pairset(::Val{N}) where N
    ps = Pairset(Vector{SPair{N}}(undef, init_pair_size),
                 0, init_pair_size)
    return ps
end

function resize_pairset!(pairset::Pairset, nnew::Int)
    if pairset.load + nnew >= pairset.size
          resize!(pairset.elems, max(2 * pairset.size,
                                     pairset.load - nnew))
          pairset.size *= 2
    end
end

function initialize_matrix(::Val{N}, nrows=0::Int) where {N}
    rows = Vector{Vector{MonIdx}}(undef, nrows)
    pivots = Vector{Int}(undef, nrows)
    pivot_size = nrows
    sigs = Vector{Sig{N}}(undef, nrows)
    parent_inds = Vector{Int}(undef, nrows)
    sig_order = Vector{Int}(undef, 0)
    col2hash = Vector{ColIdx}(undef, 0)
    coeffs = Vector{Vector{Coeff}}(undef, nrows)
    toadd = Vector{Int}(undef, nrows)

    for i in 1:nrows
        toadd[i] = 0
    end

    size = nrows
    nrows = 0
    ncols = 0
    toadd_length = 0

    return MacaulayMatrix(rows, pivots, pivot_size,
                          sigs, parent_inds, sig_order,
                          col2hash, coeffs, size, nrows,
                          ncols, toadd, toadd_length)
end
    
# Refresh and initialize matrix for `npairs` elements
function reinitialize_matrix!(matrix::MacaulayMatrix, npairs::Int)
    matrix.size = 2 * npairs
    matrix.pivot_size = 2 * npairs
    resize!(matrix.rows, matrix.size)
    resize!(matrix.pivots, matrix.pivot_size)
    for i in 1:matrix.pivot_size
        matrix.pivots[i] = 0
    end
    resize!(matrix.sigs, matrix.size)
    resize!(matrix.parent_inds, matrix.size)
    resize!(matrix.coeffs, matrix.size)
    resize!(matrix.toadd, matrix.size)
    for i in 1:2*npairs
        matrix.toadd[i] = 0
    end
    return matrix
end

# resize pivots array if needed
@inline function resize_pivots!(matrix::MacaulayMatrix,
                                symbol_ht::MonomialHashtable)
    if matrix.pivot_size < symbol_ht.load 
        pv_size = matrix.pivot_size
        new_pv_size = 2 * (symbol_ht.load)
        resize!(matrix.pivots, new_pv_size)
        @inbounds for j in pv_size+1:new_pv_size 
            matrix.pivots[j] = 0
        end
        matrix.pivot_size = new_pv_size
    end
end

# misc. small functions

function gettag(tags::Tags, i::Integer)
    return get(tags, SigIndex(i), :seq)
end

# make saturators incompatible
function make_sat_incompat!(tags::Tags, ind_order::IndOrder)
    for idx in keys(ind_order.ord)
        gettag(tags, idx) != :sat && continue
        for idx2 in keys(ind_order.ord)
            (gettag(tags, idx2) != :sat || idx2 <= idx) && continue
            ind_order.incompat[(idx, idx2)] = true
        end
    end
end

function new_ind_order(basis::Basis)
    return IndOrder((SigIndex).(collect(1:basis.input_load)),
                    Dict{Tuple{SigIndex, SigIndex}, Bool}(),
                    SigIndex(basis.input_load))
end

# insert new index
function ins_index!(ind_order::IndOrder,
                    new_ord_ind::Integer)

    @inbounds for i in eachindex(ind_order.ord)
        if ind_order.ord[i] >= new_ord_ind
            ind_order.ord[i] += one(SigIndex)
        end
    end
    push!(ind_order.ord, SigIndex(new_ord_ind))
    ind_order.max_ind += 1
end

@inline function comp_sigratio(basis::Basis, ind1::Int, ind2::Int)

    rat1 = basis.sigratios[ind1]
    rat2 = basis.sigratios[ind2]
    if rat1 == rat2
        return true
    end
    return lt_drl(rat1, rat2)
end

@inline function sigratio_comparator(basis::Basis, canonical::CanonicalMDDState, slot::Int)
    # Every terminal reached by this insertion faces the same candidate.
    new_ratio = basis.sigratios[slot]
    return function better(new_id, old_id)
        old_ratio = basis.sigratios[canonical.slot_of_id[old_id]]
        return new_ratio == old_ratio ? new_id > old_id : lt_drl(new_ratio, old_ratio)
    end
end

@inline function move_canonical_id!(canonical::CanonicalMDDState, from::Int, to::Int)
    id = canonical.basis_ids[from]
    canonical.basis_ids[to] = id
    canonical.slot_of_id[id] = to
    canonical.basis_ids[from] = 0
    return nothing
end

function insert_canonical_mdd!(canonical::CanonicalMDDState, index::Int,
                               m::Monomial, winner_id::Int, better)
    state = canonical.hashstates[index]
    root = insertion_best(canonical.roots[index], m, state, winner_id, better, canonical.stats;
                          memo=canonical.insertion_memo)
    canonical.roots[index] = root
    return root
end

function register_canonical_candidate!(basis::Basis, canonical::CanonicalMDDState, slot::Int)
    sig = basis.sigs[slot]
    i = Int(index(sig))
    while length(canonical.roots) < i
        push!(canonical.roots, EMPTY_INDEXED_DIAGRAM)
        push!(canonical.hashstates, new_indexed_hashstate())
    end

    id = length(canonical.slot_of_id) + 1
    canonical.basis_ids[slot] = id
    push!(canonical.slot_of_id, slot)

    # A pending rebuild will include this candidate with its new ID.
    canonical.hashstates[i] === nothing && return nothing
    better = sigratio_comparator(basis, canonical, slot)
    insert_canonical_mdd!(canonical, i, monomial(sig), id, better)
    return nothing
end

function invalidate_canonical_mdd!(canonical::CanonicalMDDState, i::SigIndex)
    canonical.roots[i] = EMPTY_INDEXED_DIAGRAM
    canonical.hashstates[i] = nothing
    return nothing
end

function rebuild_canonical_mdd!(basis::Basis, canonical::CanonicalMDDState, i::Int)
    stats = canonical.stats
    started = stats === nothing ? UInt64(0) : time_ns()
    root = EMPTY_INDEXED_DIAGRAM
    state = new_indexed_hashstate()

    for slots in (1:basis.input_load, basis.basis_offset:basis.basis_load)
        for slot in slots
            basis.is_red[slot] && continue
            sig = basis.sigs[slot]
            index(sig) == i || continue
            id = canonical.basis_ids[slot]
            better = sigratio_comparator(basis, canonical, slot)
            root = insertion_best(root, monomial(sig), state, id, better, stats;
                                  memo=canonical.insertion_memo, measure_construction=false)
        end
    end

    canonical.roots[i] = root
    canonical.hashstates[i] = state
    stats !== nothing && (stats.construction_ns += time_ns() - started)
    return nothing
end

function add_unit_pair!(basis::Basis{N},
                        pairset::Pairset{N},
                        ind::Integer,
                        deg::Exp) where N
    
    @inbounds basis.is_red[ind] && return
    one_mon = one_monomial(Monomial{N})
    zero_sig = (zero(SigIndex), one_mon)
    @inbounds sig = basis.sigs[ind]
    @inbounds msk = basis.sigmasks[ind]
    pairset.elems[pairset.load+1] = SPair{N}(sig, zero_sig, mask(msk),
                                             zero(DivMask), Int(ind),
                                             0, deg)
    pairset.load += 1
    return
end

# remove pairs that are rewriteable
function remove_red_pairs!(pairset::Pairset)
    iszero(pairset.load) && return
    j = 0 
    @inbounds for i in 1:pairset.load
        iszero(pairset.elems[i].top_index) && continue
        j += 1
        pairset.elems[j] = pairset.elems[i]
    end
    pairset.load = j 
end

function sort_pairset!(pairset::Pairset, from::Int, sz::Int,
                       mord::ModOrd, ind_ord::IndOrder)
    ordr = if mord == :DPOT
        Base.Sort.ord(isless, p -> p.deg, false, Base.Sort.Forward)
    elseif mord == :POT
        Base.Sort.ord(isless, p -> (ind_ord.ord[index(p.top_sig)],
                                    monomial(p.top_sig).deg),
                      false, Base.Sort.Forward)
    end
    sort!(pairset.elems, from, from+sz, def_sort_alg, ordr) 
end

function new_timer()
    return Timings(0.0, 0.0, 0.0, 0.0, 0, 0.0, 0.0, 0.0, 0.0)
end

function Base.show(io::IO, timer::Timings)
    @printf io "\n"
    @printf io "symbolic pp:         %.2f\n" timer.sym_pp_time
    @printf io "linear algebra:      %.2f\n" timer.lin_alg_time
    @printf io "select:              %.2f\n" timer.select_time
    @printf io "update:              %.2f\n" timer.update_time
    @printf io "mdd creation:        %.2f\n" timer.time_for_mdd
    @printf io "membership tests:    %.2f\n" timer.time_for_membership
    !iszero(timer.module_time) && @printf io "module construction: %.2f\n" timer.module_time
    !iszero(timer.comp_lc_time) && @printf io "splitting:           %.2f\n" timer.comp_lc_time
end

# homogenize w.r.t. the last variable
function homogenize(F::Vector{P}) where {P <: MPolyRingElem}
    R = parent(first(F))
    S, vars = polynomial_ring(base_ring(R), ["x$i" for i in 1:nvars(R)+1], internal_ordering=:degrevlex)
    res = typeof(first(F))[]
    for f in F
        ctx = MPolyBuildCtx(S)
        d = total_degree(f)
        for (e, c) in zip(exponent_vectors(f), coefficients(f))
            enew = push!(e, d - sum(e))
            push_term!(ctx, c, e)
        end
        p = finish(ctx)
        push!(res, leading_coefficient(p)^(-1) * p)
    end
    return res
end

# dehomogenize w.r.t. the last generator of the underlying ring of F into R
function _dehomogenize(F::Vector{P}, R::MPolyRing) where {P <: MPolyRingElem}
    res = typeof(first(F))[]
    for f in F
        ctx = MPolyBuildCtx(R)
        for (e, c) in zip(exponent_vectors(f), coefficients(f))
            enew = e[1:end-1]
            push_term!(ctx, c, enew)
        end
        push!(res, finish(ctx))
    end
    return res
end

function is_homog(f)
    d = total_degree(f)
    return all(e -> sum(e) == d, exponent_vectors(f))
end

function is_gb(R::MPolyRing,
               idx_bnd::SigIndex,
               ind_ord::IndOrder,
               basis::Basis{N},
               basis_ht::MonomialHashtable{N}) where N

    lms_exps = [leading_monomial(basis, basis_ht, i)
                for i in basis.basis_offset:basis.basis_load
                    if !basis.is_red[i] && cmp_ind(index(basis.sigs[i]),
                                                   idx_bnd, ind_ord)]
    base_sys = [convert_to_pol(R, [basis_ht.exponents[midx] for midx in basis.monomials[i]],
                               basis.coefficients[i])
                for i in 1:basis.input_load
                    if cmp_ind(index(basis.sigs[i]), idx_bnd, ind_ord)]
    lms = (Nemo.leading_monomial).(groebner_basis(Ideal(base_sys), complete_reduction = true))
    lms_test = [convert_to_pol(R, [lm], [one(Coeff)]) for lm in lms_exps]
    return all(lm -> any(lm2 -> divides(lm, lm2)[1], lms_test), lms)
end
