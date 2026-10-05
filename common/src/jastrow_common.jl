# common/src/jastrow_common.jl

using Bessels

"""
    calculate_constants(L::Float64, R_match::Float64) -> Tuple{Float64, Float64, Float64}

Calculates the constants C1, C2, C3 for the two-body Jastrow factor of a 2D dipolar 
Bose gas. The Jastrow factor is defined piecewise: a short-range part proportional to 
K_0(2/√r) for r < R_match, and a long-range Reatto-Chester phononic form for r > R_match.

# Input:
- `L::Float64`: Length of the periodic simulation box.
- `R_match::Float64`: Matching distance separating the short- and long-range regimes. 
                      Must satisfy 0 < R_match < L/2.

# Output:
- `Tuple{Float64, Float64, Float64}`: The constants (C1, C2, C3) entering the Jastrow 
                                      factor. Must be computed in order C3 → C2 → C1.

# Notes:
The three constants are uniquely determined by:
  1. Continuity of f_2 at R_match
  2. Continuity of f_2' at R_match  
  3. Normalization f_2(L/2) = 1
See Ref. [Astrakharchik et al., PRL 2007] for details.
"""
function calculate_constants(L::Float64, R_match::Float64)
    C3 = besselk(1, 2/sqrt(R_match))/besselk(0, 2/sqrt(R_match)) * R_match^(-3/2) * (R_match^(-2) - (L-R_match)^(-2))^(-1)
    C2 = exp(4*C3/L)
    C1 = (C2 * exp(-C3/R_match) * exp(-C3/(L-R_match)))/besselk(0, 2/sqrt(R_match))
    return C1, C2, C3
end

"""
    u_AA(r, R_match, L, Constants) -> Float64

Logarithm of the intra-layer two-body Jastrow factor, u_AA(r) = log(f_AA(r)).
Used in the Metropolis acceptance ratio and log-wavefunction evaluation.
Since f_BB = f_AA, this function is used for both AA and BB pairs. For a
single-species system (Stage1), it's used for the only species there is.

Piecewise definition:
  - r < R_match : short-range, exact two-body scattering solution ~ K_0(2/√r)
  - r ≥ R_match : long-range, phononic Reatto-Chester form
  - r ≥ L/2    : cutoff, returns 0 (f_AA = 1)
"""
function u_AA(r::Float64, R_match::Float64, L::Float64, 
              Constants::Tuple{Float64, Float64, Float64})::Float64
    if r < 1e-10    return 0.0 end
    if r >= L/2     return 0.0 end
    C1, C2, C3 = Constants
    if r < R_match
        return log(C1) + log(besselk(0, 2/sqrt(r)))
    else
        return log(C2) - C3/r - C3/(L-r)
    end
end

"""
    u_AA_prime(r, R_match, L, Constants) -> Float64

First derivative of the intra-layer log-Jastrow factor. Used in the drift
force and kinetic energy calculation.
"""
function u_AA_prime(r::Float64, R_match::Float64, L::Float64, 
                    Constants::Tuple{Float64, Float64, Float64})::Float64
    if r < 1e-10    return 0.0 end
    if r >= L/2     return 0.0 end
    _, _, C3 = Constants
    if r < R_match
        return besselk(1, 2/sqrt(r)) / besselk(0, 2/sqrt(r)) * r^(-3/2)
    else
        return C3/r^2 - C3/(L-r)^2
    end
end

"""
    u_AA_second(r, R_match, L, Constants) -> Float64

Second derivative of the intra-layer log-Jastrow factor. Used in the
Laplacian term of the local kinetic energy.
"""
function u_AA_second(r::Float64, R_match::Float64, L::Float64, 
                     Constants::Tuple{Float64, Float64, Float64})::Float64
    if r < 1e-10    return 0.0 end
    if r >= L/2     return 0.0 end
    _, _, C3 = Constants
    if r < R_match
        K0 = besselk(0, 2/sqrt(r))
        K1 = besselk(1, 2/sqrt(r))
        K2 = besselk(2, 2/sqrt(r))
        return (r)^(-3) * (((K0 * (K0 + K2))/2) - K1^2)/K0^2 - (3/2) * (K1/K0) * r^(-5/2)
    else
        return -2*C3/r^3 - 2*C3/(L-r)^3
    end
end

"""
    tail_energy(num_part) -> Float64

Finite-size tail correction for the single-layer 2D dipolar Bose gas.
Single-layer analog of the bilayer tail_energy in
jastrow_interlayer.jl — no h dependence, no AB cross-term. In units of
E/N/(nr0²)^{3/2}, as Stage1 normalizes its energies; multiply by
(nr0²)^{3/2} to add it to a plain E/N (Stage2 does this for its
single-layer reference). Lives in common because Stage2 needs it too.
"""
function tail_energy(num_part::Int)::Float64
    return 2π / sqrt(num_part)
end
