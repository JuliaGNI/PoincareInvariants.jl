using ExplicitImports
using PoincareInvariants
using Test

# Extension ignore lists are defined first and merged into the root call because
# `test_explicit_imports(PoincareInvariants; ...)` also checks any extension already
# loaded in the same process.
const MAKIE_EXT_NON_PUBLIC_IMPORTS = (
    :nsamples,  # GeometricBase (via GeometricSolutions; GeometricBase is not a direct dependency)
)
const MAKIE_EXT_NON_OWNER_IMPORTS = (
    :nsamples,  # GeometricBase (not a direct dependency)
)
const MAKIE_EXT_NON_PUBLIC_QUALIFIED = (
    :wong_colors,  # Makie
)

# Each name in an ignore tuple carries its owner in a comment.
const NON_PUBLIC_IMPORTS = (
    :nsamples,  # GeometricBase (via GeometricSolutions; GeometricBase is not a direct dependency)
)
const NON_OWNER_IMPORTS = (
    :nsamples,  # GeometricBase (not a direct dependency)
)
const NON_PUBLIC_QUALIFIED = (
    :Base,          # Main
    :ESTIMATE,      # FFTW
    :FORWARD,       # FFTW
    :NO_TIMELIMIT,  # FFTW
    :println,       # Core
    :rFFTWPlan     # FFTW
)

test_explicit_imports(PoincareInvariants;
    no_implicit_imports = false,  # submodules use implicit imports (LinearAlgebra, ChebyshevTransforms, FFTW)
    all_explicit_imports_via_owners = (;
        ignore = Tuple(unique((NON_OWNER_IMPORTS..., MAKIE_EXT_NON_OWNER_IMPORTS...)))),
    all_explicit_imports_are_public = (;
        ignore = Tuple(unique((NON_PUBLIC_IMPORTS..., MAKIE_EXT_NON_PUBLIC_IMPORTS...)))),
    all_qualified_accesses_are_public = (;
        ignore = Tuple(unique((
        NON_PUBLIC_QUALIFIED..., MAKIE_EXT_NON_PUBLIC_QUALIFIED...)))))

using CairoMakie

const MAKIE_EXT = Base.get_extension(PoincareInvariants, :PoincareInvariantsMakieExt)
@test MAKIE_EXT isa Module
test_explicit_imports(MAKIE_EXT;
    no_implicit_imports = false,  # uses implicit imports from Makie and PoincareInvariants
    all_explicit_imports_via_owners = (; ignore = MAKIE_EXT_NON_OWNER_IMPORTS),
    all_explicit_imports_are_public = (; ignore = MAKIE_EXT_NON_PUBLIC_IMPORTS),
    all_qualified_accesses_are_public = (; ignore = MAKIE_EXT_NON_PUBLIC_QUALIFIED))
