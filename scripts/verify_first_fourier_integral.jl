# Verify the loop integral of `test/FirstFourierPlans.jl`:
#
#   f(ϕ)      = R * (cos(2πϕ), sin(2πϕ)),      ϕ ∈ [0, 1]
#   θ(z)      = (-z₂, z₁)
#   ḟ(ϕ)      = 2π * R * (-sin(2πϕ), cos(2πϕ))
#   θ(f(ϕ))   = R * (-sin(2πϕ), cos(2πϕ))
#   ḟ(ϕ)⋅θ(f) = 2π * R^2 * (sin²(2πϕ) + cos²(2πϕ)) = 2π * R^2
#
# The integrand is constant in ϕ, so ∫₀¹ ḟ⋅θ dϕ = 2π * R^2 is exact.
#
# Run: julia --startup-file=no scripts/verify_first_fourier_integral.jl

using LinearAlgebra: dot
using Printf: @printf

function verify_first_fourier_integral(; radii = (0.75, 2.3), n = 1000, h = 1e-6)
    radii_vec = collect(radii)
    isempty(radii_vec) && throw(ArgumentError("radii must be non-empty"))
    all(R -> isfinite(R) && R > 0 && R != 1, radii_vec) ||
        throw(ArgumentError("all radii must be finite, positive, and != 1"))
    n >= 1 || throw(ArgumentError("n must be >= 1"))
    (isfinite(h) && 1e-12 <= h <= 1e-3) ||
        throw(ArgumentError("h must be finite with 1e-12 <= h <= 1e-3"))

    θ(z) = (-z[2], z[1])
    θ_exact(z) = (z[1], z[2])   # exact form d(‖z‖²/2), whose loop integral vanishes

    ϕs = range(0.0, 1.0; length = n + 1)[1:n]
    allpass = true

    for R in radii_vec
        f(ϕ) = (R * cospi(2 * ϕ), R * sinpi(2 * ϕ))
        ḟ(ϕ) = (2π * R * (-sinpi(2 * ϕ)), 2π * R * cospi(2 * ϕ))

        exact_integral = 2π * R^2
        # Central-difference error bound: truncation O(h^2 * (2π)^3 * R) + rounding O(eps * R / h)
        fd_tol = 10 * (h^2 * (2π)^3 * R / 6 + eps(Float64) * R / h)
        val_tol = 8 * eps(exact_integral)
        # Mean of n terms: pointwise rounding plus O(sqrt(n)) summation rounding
        quad_tol = (8 + sqrt(n)) * eps(exact_integral)

        fd_err = maximum(ϕs) do ϕ
            df_num = (f(ϕ + h) .- f(ϕ - h)) ./ (2 * h)
            maximum(abs, df_num .- ḟ(ϕ))
        end

        integrands = [dot(ḟ(ϕ), θ(f(ϕ))) for ϕ in ϕs]
        pointwise_err = maximum(g -> abs(g - exact_integral), integrands)
        quad_integral = sum(integrands) / n
        quad_err = abs(quad_integral - exact_integral)

        # Control 1: the linear-in-R expression 2π * R misses one factor of R and must fail for R ≠ 1
        wrong_linear = 2π * R
        ratio_rtol = quad_tol / exact_integral + 8 * eps(Float64)
        control_linear_fails = !isapprox(quad_integral, wrong_linear; atol = quad_tol, rtol = 0.0) &&
                               isapprox(wrong_linear / quad_integral, 1 / R; rtol = ratio_rtol)

        # Control 2: an exact one-form has zero loop integral and must fail the 2π * R^2 check
        exact_form_integral = sum(dot(ḟ(ϕ), θ_exact(f(ϕ))) for ϕ in ϕs) / n
        control_exact_fails = abs(exact_form_integral) <= quad_tol &&
                              !isapprox(exact_form_integral, exact_integral; atol = quad_tol, rtol = 0.0)

        radius_pass = (fd_err <= fd_tol) &&
                      (pointwise_err <= val_tol) &&
                      (quad_err <= quad_tol) &&
                      control_linear_fails &&
                      control_exact_fails
        allpass &= radius_pass

        @printf("R = %.2f:\n", R)
        @printf("  max |ḟ - fd(f)|          = %.3e  (tol %.3e)\n", fd_err, fd_tol)
        @printf("  max |ḟ⋅θ - 2πR²|         = %.3e  (tol %.3e)\n", pointwise_err, val_tol)
        @printf("  quadrature ∫ ḟ⋅θ dϕ      = %.16f  (exact %.16f, err %.3e)\n",
            quad_integral, exact_integral, quad_err)
        @printf("  control 2πR              = %.16f  (ratio %.6f, fails as required: %s)\n",
            wrong_linear, wrong_linear / quad_integral, control_linear_fails)
        @printf("  control exact form       = %.3e  (fails as required: %s)\n",
            exact_form_integral, control_exact_fails)
    end

    println(allpass ? "ALL CHECKS PASS" : "SOME CHECK FAILED")
    allpass || error("verify_first_fourier_integral failed")
    return allpass
end

verify_first_fourier_integral()
