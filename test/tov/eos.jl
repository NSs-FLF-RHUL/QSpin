
@testset "EoS" begin
    @testset "EoS_two_component_polytrope roundtrip" begin
        K_crust = (3 * π^2)^(2 / 3) * (hbar * 1e7)^2 / (5 * (neutron_mass * 1e3)^(8 / 3))
        ρ_b = 3e14

        EoS_Param_Stiff = (K_crust = K_crust, γ_crust = 5.0 / 3.0, γ_core = 3.0, ρ_b = ρ_b)
        EoS_Param_Soft =
            (K_crust = K_crust, γ_crust = 5.0 / 3.0, γ_core = 5.0 / 2.0, ρ_b = ρ_b)

        for params in (EoS_Param_Stiff, EoS_Param_Soft)
            EoS, EoS_inv = EoS_two_component_polytrope(params)

            # Pressure continuity at the crust-core interface
            P_below = params.K_crust * ρ_b^params.γ_crust
            K_core = params.K_crust * ρ_b^(params.γ_crust - params.γ_core)
            P_above = K_core * ρ_b^params.γ_core
            @test isapprox(P_below, P_above)
            @test isapprox(EoS(ρ_b), P_below)

            for ρ in (1e13, ρ_b, 1e15)
                @test isapprox(EoS_inv(EoS(ρ)), ρ; rtol = 1e-10)
            end
        end
    end

    @testset "EoS_GCA2018 roundtrip" begin
        EoS, EoS_inv = EoS_GCA2018()
        ρ_drip = 4.0e11
        ρ_outer = 1e10
        Ye = 0.4
        ħ_cgs = hbar * 1e7
        c_cgs = speed_of_light_vacuum * 1e2
        mn_cgs = neutron_mass * 1e3
        P_outer = ħ_cgs * c_cgs * (3 * π^2 * Ye * ρ_outer / mn_cgs)^(4 / 3) / (12 * π^2)

        # Outer crust (analytic inverse), drip interface, and inner crust / core (root finder)
        for ρ in (1e10, ρ_drip * 0.5, ρ_drip, 1e13, 1e14, 1e15)
            @test isapprox(EoS_inv(EoS(ρ)), ρ)
        end
        @test EoS(ρ_outer) ≈ P_outer
    end

    @testset "EoS_NegeleVautherin1973 vacuum" begin
        EoS, EoS_inv = EoS_NegeleVautherin1973()
        @test EoS(0.0) == 0.0
        @test EoS_inv(0.0) == 0.0
        @test isfinite(EoS(0.0))
        @test EoS_inv(EoS(1e14)) ≈ 1e14
    end

    @testset "TOV_Solve GCA2018 smoke" begin
        EoS, EoS_inv = EoS_GCA2018()
        ρ0 = 1e14
        sol = TOV_Solve(EoS_inv, [EoS(ρ0); 0.0], 1.0, 1e3, 0.0)

        @test isfinite(sol.R) && sol.R > 0
        @test isfinite(sol.M) && sol.M > 0
        @test isapprox(sol.ρr[1], ρ0)
        @test isapprox(sol.mr[1], 0.0; atol = eps(sol.M))

        @test all(>=(0), sol.Pr)
        @test all(<=(0), diff(sol.Pr))

        R_km = sol.R / 1e5
        M_solar = sol.M * 1e-3 / mass_sun
        @test 5.0 <= R_km <= 30.0
        @test 0.01 <= M_solar <= 100.0
    end
    # This begin a set of tests for the EoS
    @testset "EoS_LInterp - Matrix input" begin
        # Making density array (unsorted to check the sorting part of the scripts)
        rho = [1.1, 2.2, 3.3, 4.4, 5.5, 6.6, 7.7, 9.1, 8.8, 10.0]
        # Quadratic EoS
        press = rho .^ 2
        # Making an input array for the test
        input = [rho press]
        # Creating equation of state and its inverse function
        EOS = QSpin.TOV.EquationOfState.EoS_LInterp(input, (1, 2))
        # Comparing
        @test isapprox(EOS.EoS(rho), press)
        @test isapprox(EOS.EoS_inv(press), rho)

        @test_throws MethodError QSpin.TOV.EquationOfState.EoS_LInterp(Float64[], Int[])
        @test_throws MethodError QSpin.TOV.EquationOfState.EoS_LInterp(input, Int[])
        @test_throws MethodError QSpin.TOV.EquationOfState.EoS_LInterp(input, (1, 2, 3))
        @test_throws ErrorException(
            "EoS_indices must be within the number of columns in the input data.",
        ) QSpin.TOV.EquationOfState.EoS_LInterp(input, (1, 3))
        @test_throws ErrorException(
            "EoS_indices must be within the number of columns in the input data.",
        ) QSpin.TOV.EquationOfState.EoS_LInterp(input, (4, 3))
        # Making density array (unsorted to check the sorting part of the scripts)
        rho = [1.1, 3.3, 3.3, 4.4, 5.5, 6.6, 7.7, 9.1, 8.8, 10.0]
        # Quadratic EoS
        press = rho .^ 2
        # Making an input array for the test
        input = [rho press]
        @test_throws ErrorException(
            "EoS_indices must be within the number of columns in the input data.",
        ) QSpin.TOV.EquationOfState.EoS_LInterp(input, (1, 5))
    end
    @testset "EoS_LInterp - Path input" begin
        file_name = joinpath(@__DIR__, "test.dat")
        EOS = QSpin.TOV.EquationOfState.EoS_LInterp(file_name, (1, 2))
        a = 10.0
        b = 1e15
        N = 256
        rho = exp.(range(log(a), log(b), length = N))
        press = EOS.EoS(rho)
        @test isapprox(EOS.EoS_inv(press), rho, rtol = 0.02)
        @test minimum(press) > 0.0
        @test maximum(EOS.EoS(rho)) > 0.0

        a = 10.0
        b = 1e35
        N = 256
        press = exp.(range(log(a), log(b), length = N))
        rho = EOS.EoS_inv(press)
        @test isapprox(EOS.EoS(rho), press, rtol = 0.02)
        @test minimum(rho) >= 0.0
        @test maximum(EOS.EoS_inv(press)) >= 0.0
    end

    @testset "EoS_LInterpSkyrme - Path input" begin
        file_name = joinpath(@__DIR__, "test.dat")
        EOS = QSpin.TOV.EquationOfState.EoS_LInterpSkyrme(file_name)
        a = 10.0
        b = 1e15
        N = 256
        rho = exp.(range(log(a), log(b), length = N))
        press = EOS.EoS(rho)

        mp = EOS.EoS_mp(rho)
        mp[mp .< 0] .= 0.0
        kFn = EOS.EoS_kFn(rho)
        kFn[kFn .< 0.0] .= 0.0
        kFe = EOS.EoS_kFe(rho)
        kFe[kFe .< 0.0] .= 0.0
        Yp = EOS.EoS_Yp(rho)
        Yp[Yp .< 0.0] .= 0.0
        nb = EOS.EoS_nb(rho)
        nb[nb .< 0.0] .= 0.0

        @test isapprox(EOS.EoS_inv(press), rho, rtol = 0.02)
        @test minimum(press) >= 0.0
        @test maximum(EOS.EoS(rho)) >= 0.0

        a = 10.0
        b = 1e35
        N = 256
        press = exp.(range(log(a), log(b), length = N))
        rho = EOS.EoS_inv(press)
        @test isapprox(EOS.EoS(rho), press, rtol = 0.02)
        @test minimum(rho) >= 0.0
        @test maximum(EOS.EoS_inv(press)) >= 0.0
        @test_throws MethodError QSpin.TOV.EquationOfState.EoS_LInterpSkyrme(
            Float64[],
            Int[],
        )
        @test_throws TypeError QSpin.TOV.EquationOfState.EoS_LInterpSkyrme(
            file_name;
            EoS_indices = (1, 2, 3, 4, 5, 6, 7, 8, 9, 10),
        )
        @test_throws ErrorException(
            "EoS_indices must be within the number of columns in the input data.",
        ) QSpin.TOV.EquationOfState.EoS_LInterpSkyrme(
            file_name;
            EoS_indices = (1, 2, 3, 4, 5, 6, 7, 17),
        )
    end

end
