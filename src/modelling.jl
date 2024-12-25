"""Creates the lifted pose constraint by multiplying matrices and adding lifting
variables as needed."""
function lift_matrix(d, r, α, M, c, s)
    F, R = build_pose_constraint(d, r, α, c, s)

    LHS = reduce(jump_quadratic_product, F)
    RHS = reduce(jump_quadratic_product, R)

    view(LHS - M * RHS, 1:3, :)
end

"""Linear proxy expression for minimizing abs(angdiff(x, y))"""
function lin_abs_angdiff_proxy(cosx, sinx, y)
    2 * (1 - cosx * cos(y) - sinx * sin(y))
end

function _split_manipulator(ids)
    mid = div(length(ids), 2)
    f, s = Iterators.take(ids, mid), Iterators.drop(ids, mid)

    f, reverse(collect(s))
end

function build_pose_constraint(d, r, α, c, s)
    T(i) = dh_lin_t(c[i], s[i], d[i], α[i], r[i])
    iT(i) = dh_lin_inv_t(c[i], s[i], d[i], α[i], r[i])

    fwd, rev = _split_manipulator(eachindex(d))

    map(T, fwd), map(iT, rev)
end
