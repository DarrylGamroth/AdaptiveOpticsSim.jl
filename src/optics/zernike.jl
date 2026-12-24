"""
Store sampled Zernike modes for a telescope pupil. Populate the basis with
`compute_zernike!`.
"""
struct ZernikeBasis{T<:AbstractFloat,A<:AbstractArray{T,3}}
    n_modes::Int
    modes::A
end

function ZernikeBasis(tel::Telescope, n_modes::Int; T::Type{<:AbstractFloat}=Float64)
    n = tel.params.resolution
    modes = zeros(T, n, n, n_modes)
    return ZernikeBasis{T, typeof(modes)}(n_modes, modes)
end

# The native one-based order scans signed azimuthal orders from -n to n.
function _zernike_row_position(j::Integer)
    1 <= j <= typemax(Int) || throw(InvalidConfiguration("invalid Zernike index"))
    offset = widen(Int(j)) - 1
    n = (isqrt(8offset + 1) - 1) ÷ 2
    return Int(n), Int(offset - n * (n + 1) ÷ 2)
end

function _sequential_zernike_nm(j::Integer)
    n, k = _zernike_row_position(j)
    return n, 2k - n
end

function noll_to_nm(j::Integer)
    n, k = _zernike_row_position(j)
    m = isodd(n) ? 2div(k, 2) + 1 : 2div(k + 1, 2)
    return n, iseven(j) ? m : -m
end

function _sequential_from_noll(j::Integer)
    n, m = noll_to_nm(j)
    index = widen(n) * (n + 1) ÷ 2 + (n + m) ÷ 2 + 1
    index <= typemax(Int) || throw(InvalidConfiguration("Zernike index too large"))
    return Int(index)
end

function zernike_radial(n::Int, m::Int, r::Real)
    m = abs(m)
    (m > n || isodd(n - m)) && return zero(r)
    return _radial_jacobi(float(r), n, m)
end

"""
Evaluate the Zernike basis on the supplied telescope pupil and store the sampled modes
in the basis.
"""
function compute_zernike!(zb::ZernikeBasis, tel::Telescope)
    Base.require_one_based_indexing(zb.modes, pupil_mask(tel))
    n = tel.params.resolution
    cx = (n + 1) / 2
    cy = (n + 1) / 2
    scale = n / 2

    for j in 1:zb.n_modes
        n_mode, m_mode = _sequential_zernike_nm(j)
        @inbounds for i in 1:n, k in 1:n
            if pupil_mask(tel)[i, k]
                x = (i - cx) / scale
                y = (k - cy) / scale
                r = sqrt(x^2 + y^2)
                theta = atan(y, x)
                radial = zernike_radial(n_mode, m_mode, r)
                if m_mode >= 0
                    zb.modes[i, k, j] = radial * cos(m_mode * theta)
                else
                    zb.modes[i, k, j] = radial * sin(abs(m_mode) * theta)
                end
            else
                zb.modes[i, k, j] = zero(eltype(zb.modes))
            end
        end
    end
    return zb
end
