@testitem "utils" begin
    # Interpolation
    D = legendre_derivative_operator(-1.0, 1.0, 5)
    x = 0.5
    nodes = grid(D)
    values = sin.(nodes)
    baryweights = PolynomialBases.barycentric_weights(nodes)
    f = interpolate(x, values, nodes, baryweights)

    e_M = SimpleDiscontinuousGalerkin.interpolation_operator(x, D)
    # The interpolation coincides with the barycentric interpolation and is exact
    # for polynomials up to degree 4
    @test isapprox(e_M' * values, f, atol = 1.0e-14)
    for p in 0:4
        @test isapprox(e_M' * nodes .^ p, x^p, atol = 1.0e-14)
    end

    D = derivative_operator(MattssonNordström2004(), 1, 2, -1.1, 2.6, 20)
    nodes = grid(D)

    e_M = SimpleDiscontinuousGalerkin.interpolation_operator(x, D)
    # The interpolation is exact for polynomials up to the accuracy order
    for p in 0:accuracy_order(D)
        @test isapprox(e_M' * nodes .^ p, x^p, atol = 1.0e-14)
    end

    # convergence test
    convergence_test(default_example(), 3, interval = 1000)
    @test_throws ArgumentError convergence_test(default_example(), 1)
    # The example does not define `N_elements`
    @test_throws ArgumentError convergence_test(joinpath(examples_dir(), "burgers",
                                                         "exact_riemann_solver.jl"), 2)
    # `Ns` is not modified and ranges can be passed
    Ns = [32, 16]
    eoc_mean_values, _ = convergence_test(default_example(), Ns, interval = 1000,
                                          io = devnull)
    @test Ns == [32, 16]
    eoc_mean_values_range, _ = convergence_test(default_example(), 16:16:32,
                                                interval = 1000, io = devnull)
    @test eoc_mean_values_range == eoc_mean_values
    polydegs = [1, 3, 5]
    for polydeg in polydegs
        eoc_mean_values, _ = convergence_test(default_example(), 3, N_elements = 16,
                                              tspan = (0.0, 1.0), polydeg = polydeg,
                                              abstol = 1e-14, reltol = 1e-14,
                                              interval = 1000)
        @test isapprox(eoc_mean_values[:l2][1], polydeg + 1, atol = 0.15)
        @test isapprox(eoc_mean_values[:linf][1], polydeg + 1, atol = 0.15)

        # Passing the resolutions instead of the number of iterations runs the same
        # simulations. Since this is expensive, we check it only for one polynomial degree.
        if polydeg == 3
            eoc_mean_values2, _ = convergence_test(default_example(), [16, 32, 64],
                                                   tspan = (0.0, 1.0), polydeg = polydeg,
                                                   abstol = 1e-14, reltol = 1e-14,
                                                   interval = 1000)
            @test eoc_mean_values2 == eoc_mean_values
        end
    end
end

@testitem "equations" begin
    equations = @test_nowarn LinearAdvectionEquation1D(-2.0)
    @test_nowarn print(equations)
    @test_nowarn display(equations)
    @test ndims(equations) == 1
    @test SimpleDiscontinuousGalerkin.nvariables(equations) == 1
    @test SimpleDiscontinuousGalerkin.get_name(equations) == "LinearAdvectionEquation1D"

    u1 = [SVector(1.0), SVector(-2.0)]
    for conversion in (cons2cons, cons2prim)
        @test length(varnames(conversion, equations)) ==
              length(conversion(first(u1), equations))
    end
    @test cons2cons.(u1, equations) == u1
    @test cons2entropy.(u1, equations) == u1
    @test prim2cons.(cons2prim.(u1, equations), equations) == u1
    @test flux.(u1, equations) == [SVector(-2.0), SVector(4.0)]
    @test flux_central.(u1, u1, equations) == flux.(u1, equations)
    @test flux_godunov.(u1, u1, equations) == flux.(u1, equations)
    @test flux_lax_friedrichs.(u1, u1, equations) == flux.(u1, equations)

    equations = @test_nowarn BurgersEquation1D()
    for conversion in (cons2cons, cons2prim)
        @test length(varnames(conversion, equations)) ==
              length(conversion(first(u1), equations))
    end
    @test cons2cons.(u1, equations) == u1
    @test cons2entropy.(u1, equations) == u1
    @test prim2cons.(cons2prim.(u1, equations), equations) == u1
    @test flux_godunov.(u1, u1, equations) == flux.(u1, equations)
    @test flux_lax_friedrichs.(u1, u1, equations) == flux.(u1, equations)
    @test flux_ec.(u1, u1, equations) == flux.(u1, equations)
    # Transonic rarefaction: the Godunov state is the sonic point u = 0
    @test @inferred(flux_godunov(SVector(-1.0), SVector(1.0), equations)) == SVector(0.0)
    @test @inferred(flux_godunov(SVector(-1.0f0), SVector(1.0f0), equations)) isa
          SVector{1, Float32}
    # Rarefaction fan of the exact Riemann solver
    riemann_solver = RiemannSolver(RiemannProblem(SVector(-1.0), SVector(1.0)), equations)
    sol = solve(riemann_solver, range(-1.0, 1.0, length = 5), [0.5, 1.0])
    @test sol[1] == SVector.([-1.0, -1.0, 0.0, 1.0, 1.0])
    @test sol[2] == SVector.([-1.0, -0.5, 0.0, 0.5, 1.0])

    u2 = [SVector(1.0, 2.0), SVector(-2.0, -3.0)]
    equations = @test_nowarn MaxwellEquations1D(3.12)
    # Everything is printed to the `IO` passed to `show`
    @test sprint(show, MIME"text/plain"(), equations) ==
          "MaxwellEquations1D\n#variables: 2\n    variable 1: E\n    variable 2: B"
    for conversion in (cons2cons, cons2prim, electric_field, magnetic_field)
        @test length(varnames(conversion, equations)) ==
              length(conversion(first(u2), equations))
    end
    @test cons2cons.(u2, equations) == u2
    @test all(isapprox.(cons2entropy.(u2, equations),
                        [SVector(1.0, 19.4688), SVector(-2.0, -29.2032)]))
    @test prim2cons.(cons2prim.(u2, equations), equations) == u2
    @test electric_field.(u2, equations) == [1.0, -2.0]
    @test magnetic_field.(u2, equations) == [2.0, -3.0]
    @test flux_godunov.(u2, u2, equations) == flux.(u2, equations)
    @test flux_lax_friedrichs.(u2, u2, equations) == flux.(u2, equations)

    u3 = [SVector(1.0, 2.0, 4.0), SVector(2.0, 3.0, 3.0)]
    equations = @test_nowarn CompressibleEulerEquations1D(1.4)
    for conversion in (cons2cons, cons2prim, density, momentum, velocity, pressure,
                       density_pressure, entropy_thermodynamic, entropy,
                       energy_total, energy_kinetic, energy_internal,
                       energy_internal_specific)
        @test length(varnames(conversion, equations)) ==
              length(conversion(first(u3), equations))
    end
    @test cons2cons.(u3, equations) == u3
    @test all(isapprox.(cons2entropy.(u3, equations),
                        [
                            SVector(1.5578588782855252, 2.5, -1.25),
                            SVector(1.4359471427746477, 10.0, -6.666666666666668)
                        ]))
    @test prim2cons.(cons2prim.(u3, equations), equations) == u3
    @test density.(u3, equations) == [1.0, 2.0]
    @test velocity.(u3, equations) == [2.0, 1.5]
    @test momentum.(u3, equations) == [2.0, 3.0]
    @test all(isapprox.(pressure.(u3, equations), [0.8, 0.3]))
    @test all(isapprox.(density_pressure.(u3, equations), [0.8, 0.6]))
    @test all(isapprox.(entropy_thermodynamic.(u3, equations),
                        [-0.22314355131421, -2.1743788571098595]))
    @test all(isapprox.(entropy_math.(u3, equations),
                        [0.557858878285525, 10.871894285549299]))
    @test energy_total.(u3, equations) == [4.0, 3.0]
    @test all(isapprox.(flux_lax_friedrichs.(u3, u3, equations), flux.(u3, equations)))
    @test all(isapprox.(flux_hll.(u3, u3, equations), flux.(u3, equations)))
    @test all(isapprox.(flux_ranocha.(u3, u3, equations), flux.(u3, equations)))
    @test all(isapprox.(flux_godunov.(u3, u3, equations), flux.(u3, equations)))

    @test_nowarn print(FluxLaxFriedrichs())
    @test_nowarn display(FluxLaxFriedrichs())
    @test_nowarn print(FluxHLL())
    @test_nowarn display(FluxHLL())
    @test_nowarn print(SimpleDiscontinuousGalerkin.DissipationLocalLaxFriedrichs())
    @test_nowarn display(SimpleDiscontinuousGalerkin.DissipationLocalLaxFriedrichs())
    @test_nowarn print(SimpleDiscontinuousGalerkin.FluxPlusDissipation(flux_godunov,
                                                                       SimpleDiscontinuousGalerkin.DissipationLocalLaxFriedrichs()))
    @test_nowarn display(SimpleDiscontinuousGalerkin.FluxPlusDissipation(flux_godunov,
                                                                         SimpleDiscontinuousGalerkin.DissipationLocalLaxFriedrichs()))
end

@testitem "boundary_conditions" begin
    @test_nowarn print(boundary_condition_periodic)
    @test_nowarn print(boundary_condition_do_nothing)
    @test_nowarn print(BoundaryConditionDirichlet((x, t, equations) -> SVector(0.0)))
end

@testitem "mesh" begin
    coordinates_min = 0.0
    coordinates_max = 1.0
    N = 10
    mesh = Mesh(coordinates_min, coordinates_max, N)
    @test repr(mesh) == "Mesh{Float64} with 10 elements from 0.0 to 1.0"
    @test_nowarn print(mesh)
    @test_nowarn display(mesh)
    @test_nowarn show(IOContext(stdout, :compact => false), mesh)
    @test ndims(mesh) == 1
    @test SimpleDiscontinuousGalerkin.nelements(mesh) == N
    @test real(mesh) == Float64
    @test SimpleDiscontinuousGalerkin.xmin(mesh) == coordinates_min
    @test SimpleDiscontinuousGalerkin.xmax(mesh) == coordinates_max

    mesh = InhomogeneousMesh(coordinates_min:0.1:coordinates_max)
    @test repr(mesh) == "InhomogeneousMesh{Float64} with 10 elements from 0.0 to 1.0"
    @test_nowarn print(mesh)
    @test_nowarn display(mesh)
    @test_nowarn show(IOContext(stdout, :compact => false), mesh)
    @test ndims(mesh) == 1
    @test SimpleDiscontinuousGalerkin.nelements(mesh) == 10
    @test real(mesh) == Float64
    @test SimpleDiscontinuousGalerkin.xmin(mesh) == coordinates_min
    @test SimpleDiscontinuousGalerkin.xmax(mesh) == coordinates_max

    mesh_left = Mesh(-1.0, 0.1, 5)
    mesh_right = Mesh(-0.1, 1.0, 5)
    mesh = OversetGridMesh(mesh_left, mesh_right)
    @test_nowarn print(mesh)
    @test_nowarn display(mesh)
    @test_nowarn show(IOContext(stdout, :compact => false), mesh)
    @test ndims(mesh) == 1
    @test SimpleDiscontinuousGalerkin.nelements(mesh) == 10
    @test real(mesh) == Float64
    @test SimpleDiscontinuousGalerkin.xmin(mesh) == -1.0
    @test SimpleDiscontinuousGalerkin.xmax(mesh) == 1.0
    @test SimpleDiscontinuousGalerkin.left_overlap_element(mesh) == 5
    @test SimpleDiscontinuousGalerkin.right_overlap_element(mesh) == 1

    # Integer coordinates are converted to floating point numbers
    mesh = Mesh(-1, 1, Int32(8))
    @test real(mesh) == Float64
    @test SimpleDiscontinuousGalerkin.nelements(mesh) == 8
    mesh = InhomogeneousMesh([1, 0, 2])
    @test real(mesh) == Float64
    @test SimpleDiscontinuousGalerkin.xmin(mesh) == 0.0
    @test real(Mesh(-1.0f0, 1, 4)) == Float32

    # Invalid input
    @test_throws ArgumentError Mesh(1.0, -1.0, 10)
    @test_throws ArgumentError Mesh(-1.0, 1.0, 0)
    @test_throws ArgumentError InhomogeneousMesh([0.0])
    @test_throws ArgumentError InhomogeneousMesh([0.0, 0.5, 0.5, 1.0])
    @test_throws BoundsError SimpleDiscontinuousGalerkin.left_element_boundary(mesh_left, 7)
    # `mesh_right` is contained in `mesh_left`
    @test_throws ArgumentError OversetGridMesh(Mesh(0.0, 2.0, 4), Mesh(0.5, 1.0, 2))
    # The meshes are swapped
    @test_throws ArgumentError OversetGridMesh(mesh_right, mesh_left)
    # The meshes do not overlap
    @test_throws ArgumentError OversetGridMesh(Mesh(0.0, 1.0, 4), Mesh(2.0, 3.0, 4))
end

@testitem "surface integrals" begin
    @test SurfaceIntegralStrongForm((flux_central, flux_central)) ==
          SurfaceIntegralStrongForm(flux_central) == SurfaceIntegralStrongForm()
    integral = SurfaceIntegralStrongForm(flux_central)
    @test_nowarn print(integral)
    @test_nowarn display(integral)

    @test SurfaceIntegralWeakForm((flux_central, flux_central)) ==
          SurfaceIntegralWeakForm(flux_central) == SurfaceIntegralWeakForm()
    integral = SurfaceIntegralWeakForm(flux_central)
    @test_nowarn print(integral)
    @test_nowarn display(integral)
end

@testitem "volume integrals" begin
    for integral in (VolumeIntegralStrongForm(),
                     VolumeIntegralWeakForm(),
                     VolumeIntegralFluxDifferencing(flux_central),
                     VolumeIntegralFluxDifferencingStrongForm(flux_central))
        @test_nowarn print(integral)
        @test_nowarn display(integral)
    end
end

@testitem "flux differencing without boundary nodes" tags=[:sbp_operators_extra] begin
    using SummationByPartsOperatorsExtra: polynomialbases_derivative_operator
    using SimpleDiscontinuousGalerkin: compute_coefficients, rhs!

    equations = LinearAdvectionEquation1D(2.0)
    mesh = Mesh(-1.0, 1.0, 4)
    D = polynomialbases_derivative_operator(GaussLegendre, -1.0, 1.0, 4)
    function create_semi(surface_integral, volume_integral)
        solver = FDSBP(D; surface_integral, volume_integral)
        return Semidiscretization(mesh, equations, initial_condition_convergence_test,
                                  solver; boundary_conditions = boundary_condition_periodic)
    end

    # The weak form of flux differencing requires the boundary nodes
    @test_throws ArgumentError create_semi(SurfaceIntegralWeakForm(flux_godunov),
                                           VolumeIntegralFluxDifferencing(flux_central))

    # The strong form can be used and coincides with `VolumeIntegralStrongForm` for `flux_central`
    function compute_rhs(volume_integral)
        semi = create_semi(SurfaceIntegralStrongForm(flux_godunov), volume_integral)
        u = compute_coefficients(initial_condition_convergence_test, 0.0, semi)
        du = similar(u)
        rhs!(du, u, semi, 0.0)
        return du
    end
    @test compute_rhs(VolumeIntegralFluxDifferencingStrongForm(flux_central)) ≈
          compute_rhs(VolumeIntegralStrongForm())
end

@testitem "solvers" begin
    solver = DGSEM(polydeg = 3)
    @test_nowarn summary(solver)
    @test_nowarn print(solver)
    @test_nowarn display(solver)

    D = derivative_operator(MattssonNordström2004(), 1, 2, -1.0, 1.0, 4)
    solver = FDSBP(D)
    @test_nowarn summary(solver)
    @test_nowarn print(solver)
    @test_nowarn display(solver)

    Ds = [derivative_operator(MattssonNordström2004(), 1, 2, -1.0, 1.0, 4),
        derivative_operator(MattssonNordström2004(), 1, 2, -1.0, 1.0, 5)]
    solver = PerElementFDSBP(Ds)
    @test_nowarn summary(solver)
    @test_nowarn print(solver)
    @test_nowarn display(solver)
end

@testitem "semidiscretization" begin
    equations = LinearAdvectionEquation1D(2.0)
    mesh = Mesh(0.0, 1.0, 5)
    boundary_conditions = (boundary_condition_do_nothing, boundary_condition_periodic)
    D_leg = legendre_derivative_operator(-2.0, 3.0, 4)
    solver = DGSEM(polydeg = 3)
    semi = Semidiscretization(mesh, equations, initial_condition_convergence_test, solver;
                              boundary_conditions)
    @test_nowarn print(semi)
    @test_nowarn display(semi)
    @test ndims(semi) == 1
    @test real(semi) == Float64
    @test SimpleDiscontinuousGalerkin.nvariables(semi) == 1
    @test SimpleDiscontinuousGalerkin.nelements(semi) == 5
    @test SimpleDiscontinuousGalerkin.ndofs(semi) == 20
    @test nnodes(semi, 2) == 4
    @test eachnode(semi, 2) == 1:4

    @test all(isapprox.(grid(semi),
                        [0.0 0.2 0.4 0.6 0.8;
                         0.05527864045000422 0.25527864045000426 0.4552786404500042 0.6552786404500043 0.8552786404500042;
                         0.14472135954999582 0.34472135954999583 0.5447213595499958 0.7447213595499959 0.9447213595499958;
                         0.2 0.4 0.6 0.8 1.0], atol = 1.0e-14))

    using RecursiveArrayToolsRaggedArrays: RaggedVectorOfArray
    D_leg_2 = legendre_derivative_operator(-1.0, 1.0, 3)
    Ds = [isodd(element) ? D_leg_2 : D_leg for element in eachelement(mesh)]
    solver = PerElementFDSBP(Ds, surface_flux = flux_godunov)
    @test_throws ArgumentError Semidiscretization(Mesh(0.0, 1.0, 4), equations,
                                                  initial_condition_convergence_test,
                                                  solver; boundary_conditions)
    semi = Semidiscretization(mesh, equations, initial_condition_convergence_test, solver;
                              boundary_conditions)
    @test isapprox(grid(semi),
                   RaggedVectorOfArray([[0.0, 0.1, 0.2],
                                           [
                                               0.2,
                                               0.2552786404500042,
                                               0.34472135954999583,
                                               0.4
                                           ],
                                           [0.4, 0.5, 0.6],
                                           [
                                               0.6,
                                               0.6552786404500043,
                                               0.7447213595499959,
                                               0.8
                                           ],
                                           [0.8, 0.9, 1.0]]), atol = 1.0e-14)
end

@testitem "allocations" begin
    using SimpleDiscontinuousGalerkin: compute_coefficients, rhs!

    # Use a function to avoid measuring allocations caused by global variables
    function allocations_rhs(semi)
        u = compute_coefficients(initial_condition_convergence_test, 0.0, semi)
        du = similar(u)
        rhs!(du, u, semi, 0.0)
        return @allocated rhs!(du, u, semi, 0.0)
    end

    D_1 = legendre_derivative_operator(-1.0, 1.0, 4)
    D_2 = legendre_derivative_operator(-1.0, 1.0, 3)
    strong_form = (; surface_integral = SurfaceIntegralStrongForm(flux_godunov),
                   volume_integral = VolumeIntegralStrongForm())
    advection = LinearAdvectionEquation1D(2.0)
    euler = CompressibleEulerEquations1D(1.4)
    mesh = Mesh(-1.0, 1.0, 8)
    overset_mesh = OversetGridMesh(Mesh(-1.0, 0.1, 4), Mesh(-0.1, 1.0, 4))
    flux_differencing = VolumeIntegralFluxDifferencing(flux_central)
    per_element_solver = PerElementFDSBP([isodd(element) ? D_1 : D_2 for element in 1:8];
                                         strong_form...)
    configurations = [
        (advection, DGSEM(polydeg = 3, surface_flux = flux_godunov), mesh),
        (advection, DGSEM(; polydeg = 3, strong_form...), mesh),
        (advection,
         DGSEM(polydeg = 3, surface_flux = flux_godunov,
               volume_integral = flux_differencing),
         mesh),
        (advection, per_element_solver, mesh),
        (euler, DGSEM(polydeg = 3, surface_flux = flux_hll), mesh),
        (advection, DGSEM(polydeg = 3, surface_flux = flux_godunov), overset_mesh)
    ]
    for (equations, solver, mesh) in configurations
        semi = Semidiscretization(mesh, equations, initial_condition_convergence_test,
                                  solver; boundary_conditions = boundary_condition_periodic)
        @test allocations_rhs(semi) == 0
    end
end

@testitem "overset grid" begin
    using SimpleDiscontinuousGalerkin: compute_coefficients, max_dt, calc_error_norms

    # Different resolutions on the two meshes lead to different stable time steps.
    # The time step of the overset grid needs to be stable on both meshes.
    equations = LinearAdvectionEquation1D(1.0)
    solver = DGSEM(polydeg = 3, surface_flux = flux_godunov)
    mesh_left = Mesh(-1.0, 0.1, 4)
    mesh_right = Mesh(-0.1, 1.0, 40)
    mesh = OversetGridMesh(mesh_left, mesh_right)
    semi = Semidiscretization(mesh, equations, initial_condition_convergence_test, solver;
                              boundary_conditions = boundary_condition_periodic)
    u = compute_coefficients(initial_condition_convergence_test, 0.0, semi)
    u_left, u_right = u
    solver_left, solver_right = semi.solver
    dt = max_dt(u, 0.0, mesh, equations, semi.solver, semi.cache)
    dt_left = max_dt(u_left, 0.0, mesh_left, equations, solver_left, semi.cache.cache_left)
    dt_right = max_dt(u_right, 0.0, mesh_right, equations, solver_right,
                      semi.cache.cache_right)
    @test dt_right < dt_left
    @test dt == dt_right

    # The L2 error is normalized by the length of the integrated domain, such that a
    # constant error yields this constant
    u_left .-= 0.3
    u_right .-= 0.3
    l2, linf = calc_error_norms(u, 0.0, semi)
    @test l2 ≈ [0.3]
    @test linf ≈ [0.3]

    # The Linf error is the maximum over both meshes for each variable separately
    equations = MaxwellEquations1D(1.0)
    mesh = OversetGridMesh(Mesh(-1.0, 0.1, 10), Mesh(-0.1, 1.0, 10))
    semi = Semidiscretization(mesh, equations, initial_condition_convergence_test, solver;
                              boundary_conditions = boundary_condition_periodic)
    u = compute_coefficients(initial_condition_convergence_test, 0.0, semi)
    u_left, u_right = u
    u_left[2, :, :] .+= 0.01
    u_right[1, :, :] .+= 0.1
    l2, linf = calc_error_norms(u, 0.0, semi)
    @test linf ≈ [0.1, 0.01]
end

@testitem "Jacobian" setup=[Setup] begin
    using LinearAlgebra: eigvals
    using DoubleFloats: Double64
    # Needed for `eigvals` of `Double64` matrices with DoubleFloats.jl v2
    using GenericLinearAlgebra: GenericLinearAlgebra
    trixi_include(@__MODULE__, joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection.jl"),
                  tspan = (0.0, 0.01))
    J = @test_nowarn jacobian_fd(semi)
    # This is stable
    @test maximum(real, eigvals(J)) < 0.0

    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection_float32.jl"),
                  RealT = Double64, tspan = (0.0, 0.01))
    J = @test_nowarn jacobian_fd(semi)
    # This is stable
    @test maximum(real, eigvals(J)) < sqrt(eps(Double64))
    @test eltype(J) == Double64

    trixi_include(@__MODULE__, joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection.jl"),
                  tspan = (0.0, 0.01), surface_flux = flux_central)
    J = @test_nowarn jacobian_fd(semi)
    # This is conservative
    @test maximum(abs.(real.(eigvals(J)))) < 1e-7

    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection_per_element.jl"),
                  tspan = (0.0, 0.01))
    J = @test_nowarn jacobian_fd(semi)
    # This is stable
    @test maximum(real, eigvals(J)) < 1e-7

    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection_overset_grid.jl"),
                  tspan = (0.0, 0.01))
    J = @test_nowarn jacobian_fd(semi)
    # This has some eigenvalues with slightly positive real part
    @test count(real.(eigvals(J)) .> 1e-7) == 10
    @test maximum(real, eigvals(J)) < 1e-3

    trixi_include(@__MODULE__,
                  joinpath(EXAMPLES_DIR_ADVECTION,
                           "linear_advection_overset_grid_per_element.jl"),
                  tspan = (0.0, 0.01))
    J = @test_nowarn jacobian_fd(semi)
    # This is stable
    @test maximum(real, eigvals(J)) < 1e-7

    trixi_include(@__MODULE__, joinpath(EXAMPLES_DIR_MAXWELL, "maxwell_overset_grid.jl"),
                  tspan = (0.0, 0.01))
    J = @test_nowarn jacobian_fd(semi)
    # This has some eigenvalues with slightly positive real part
    @test count(real.(eigvals(J)) .> 1e-7) == 20
    @test maximum(real, eigvals(J)) < 1e-3
end

@testitem "SummaryCallback" begin
    summary_callback = SummaryCallback()
    @test_nowarn print(summary_callback)
    @test_nowarn display(summary_callback)
end

@testitem "AnalysisCallback" setup=[Setup] begin
    trixi_include(@__MODULE__, joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection.jl"),
                  tspan = (0.0, 0.01))
    @test_nowarn print(analysis_callback)
    @test_nowarn display(analysis_callback)
    l2, linf = analysis_callback(sol)
    errs = errors(analysis_callback)
    @test l2[1] == errs.l2_error[end]
    @test linf[1] == errs.linf_error[end]
end

@testitem "AnalysisCallback errors" begin
    using OrdinaryDiffEqLowStorageRK: solve, RDPK3SpFSAL49

    equations = LinearAdvectionEquation1D(2.0)
    mesh = Mesh(-1.0, 1.0, 10)
    solver = DGSEM(polydeg = 3, surface_flux = flux_godunov)
    semi = Semidiscretization(mesh, equations, initial_condition_convergence_test, solver;
                              boundary_conditions = boundary_condition_periodic)
    ode = semidiscretize(semi, (0.0, 0.01))
    function solve_and_get_errors(; kwargs...)
        analysis_callback = AnalysisCallback(semi; interval = 1, io = devnull, kwargs...)
        solve(ode, RDPK3SpFSAL49(); callback = analysis_callback, save_everystep = false)
        return errors(analysis_callback)
    end
    errs = solve_and_get_errors(extra_analysis_errors = (:conservation_error,))
    @test keys(errs) == (:l2_error, :linf_error, :conservation_error)

    # Unsupported errors are ignored with a warning
    message = "Analysis error foo is not supported and will be ignored."
    extra_analysis_errors = (:conservation_error, :foo)
    @test_logs (:warn, message) AnalysisCallback(semi; extra_analysis_errors)
    errs_foo = @test_logs (:warn, message) solve_and_get_errors(; extra_analysis_errors)
    @test errs_foo == errs

    # The errors are stored according to their names, independent of the order
    errs_reversed = solve_and_get_errors(analysis_errors = [:conservation_error,
                                             :linf_error, :l2_error])
    @test keys(errs_reversed) == (:conservation_error, :linf_error, :l2_error)
    for name in keys(errs)
        @test errs_reversed[name] == errs[name]
    end
    errs_conservation = solve_and_get_errors(analysis_errors = [:conservation_error])
    @test keys(errs_conservation) == (:conservation_error,)
    @test errs_conservation.conservation_error == errs.conservation_error
end

@testitem "StepsizeCallback" setup=[Setup] begin
    stepsize_callback = StepsizeCallback(cfl = 1.0)
    @test_nowarn print(stepsize_callback)
    @test_nowarn display(stepsize_callback)
end

@testitem "RiemannSolver" setup=[Setup] begin
    include(joinpath(EXAMPLES_DIR_ADVECTION, "exact_riemann_solver.jl"))
    @test_nowarn print(prob)
    @test_nowarn display(prob)
    @test_nowarn print(solver)
    @test_nowarn display(solver)
    @test_nowarn print(sol)
    @test_nowarn display(sol)

    using Plots
    @test_nowarn plot(sol)
    @test_nowarn plot(sol; step = 10)

    include(joinpath(EXAMPLES_DIR_BURGERS, "exact_riemann_solver.jl"))
    include(joinpath(EXAMPLES_DIR_MAXWELL, "exact_riemann_solver.jl"))
    include(joinpath(EXAMPLES_DIR_EULER, "exact_riemann_solver.jl"))
    @test_nowarn plot(sol; step = 10, conversion = energy_internal)
    @test_nowarn plot(sol; step = 10, conversion = cons2prim)
    # 123 problem (challenging and needs bracketing method)
    u_ll = prim2cons(SVector(1.0, -2.0, 0.4), equations)
    u_rr = prim2cons(SVector(1.0, 2.0, 0.4), equations)
    trixi_include(joinpath(EXAMPLES_DIR_EULER, "exact_riemann_solver.jl"),
                  u_ll = u_ll, u_rr = u_rr)
end

@testitem "visualization" setup=[Setup] begin
    using Plots
    include(joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection.jl"))
    @test_nowarn plot(flat_grid(semi), get_variable(sol.u[end], 1, semi))
    @test_nowarn plot(semi => sol)
    @test_nowarn plot(semi => sol, plot_initial = true)
    @test_nowarn plot(semi => sol, step = 5)
    @test_nowarn plot(semi, sol, plot_initial = true, step = 6)

    include(joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection_per_element.jl"))
    @test_nowarn plot(flat_grid(semi), get_variable(sol.u[end], 1, semi))
    @test_nowarn plot(semi, sol, plot_initial = true, step = 6)
    @test_nowarn plot(semi, sol, plot_initial = true, plot_analytical = true, step = 6)
    @test_nowarn plot(semi => sol, plot_initial = true, step = 6, conversion = cons2cons)
    @test_nowarn plot(analysis_callback)
    @test_nowarn plot(analysis_callback, what = (:errors,))
    @test_nowarn plot(analysis_callback, what = (:integrals, :errors))
    @test_throws ArgumentError plot(analysis_callback,
                                    start_from = length(tstops(analysis_callback)))

    include(joinpath(EXAMPLES_DIR_ADVECTION, "linear_advection_overset_grid.jl"))
    @test_nowarn plot(semi => sol, plot_initial = true, step = 6)
    @test_nowarn plot(semi, sol, plot_initial = true, plot_analytical = true, step = 6)
    x_left, x_right = flat_grid(semi)
    u_left, u_right = get_variable(sol.u[end], 1, semi)
    @test_nowarn plot(x_left, u_left, label = "left")
    @test_nowarn plot!(x_right, u_right, label = "right")

    include(joinpath(EXAMPLES_DIR_ADVECTION,
                     "linear_advection_overset_grid_per_element.jl"))
    @test_nowarn plot(semi => sol, plot_initial = true, step = 6)
    @test_nowarn plot(semi => sol, plot_initial = true, plot_analytical = true, step = 6)

    include(joinpath(EXAMPLES_DIR_EULER, "compressible_euler_overset_grid.jl"))
    @test_nowarn plot(semi => sol, plot_initial = true, step = 6)
    @test_nowarn plot(semi => sol, plot_initial = true, step = 6, conversion = cons2cons)
    @test_nowarn plot(semi => sol, step = 6, conversion = energy_internal_specific)
end
