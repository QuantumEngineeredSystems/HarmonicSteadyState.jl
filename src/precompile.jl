@compile_workload begin
    let
        _Prob1 = HomotopyContinuationProblem{
            Float64,
            _SLPImplicitJacobian,
            HarmonicEquation{DifferentialEquation},
            FirstOrderSpectrum{_SLPImplicitJacobian},
        }
        _Res1 = Result{
            1,
            ComplexF64,
            Float64,
            _SLPImplicitJacobian,
            HarmonicEquation{DifferentialEquation},
            FirstOrderSpectrum{_SLPImplicitJacobian},
            _Prob1,
        }

        steady_state_pipeline =
            (
                eom::HarmonicEquation{DifferentialEquation},
                swept::OrderedDict{Num,Vector{Float64}},
                fixed::OrderedDict{Num,Float64},
                raw_swept::OrderedDict{Num,Any},
                raw_fixed::OrderedDict{Num,Any},
                prob::_Prob1,
                input_1d::Vector{Vector{Float64}},
                res::_Res1,
                slp_scalar::_SLPScalar,
                sym::Num,
            ) -> begin
                raw_swept[sym] = range(0.0, 1.0, 2)
                raw_fixed[sym] = 1.0
                Vector{Float64}(range(0.0, 1.0, 2))
                promote_types(raw_swept, raw_fixed)
                HC.System(eom)
                HC_wrapper._number_to_hc_expr(1 // 2)
                _number_to_slp(1 // 2)
                _build_problem(eom, swept, fixed, true, nothing)
                HomotopyContinuationProblem(
                    prob.variables,
                    prob.parameters,
                    swept,
                    fixed,
                    prob.system,
                    prob.jacobian,
                    eom,
                )
                get_steady_states(eom, raw_swept, raw_fixed)
                get_steady_states(eom, raw_swept, raw_fixed; show_progress=false)
                get_steady_states(
                    eom,
                    WarmUp(TotalDegree()),
                    raw_swept,
                    raw_fixed;
                    show_progress=false,
                )
                get_steady_states(
                    eom, Monodromy(), raw_swept, raw_fixed; show_progress=false
                )
                run = HC.RunSettings(;
                    executor=HC.ThreadedExecutor(),
                    seed=DEFAULT_SEED,
                    show_progress=false,
                )
                _solve_eom_steady_states(
                    eom,
                    WarmUp(),
                    swept,
                    fixed,
                    nothing,
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                    :nearest,
                    true,
                    false,
                )
                _get_steady_states(
                    prob,
                    WarmUp(),
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                    :nearest,
                    true,
                    false,
                )
                get_solutions(
                    prob,
                    WarmUp(),
                    input_1d,
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                )
                get_solutions(
                    prob,
                    WarmUp(TotalDegree()),
                    input_1d,
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                )
                get_solutions(
                    prob,
                    WarmUp(Monodromy()),
                    input_1d,
                    run,
                    HC.CompileMode.INTERPRETED,
                    AUTO_COORDINATES,
                )
                _sort_solutions!(res, :nearest, false)
                _classify_default!(res)
                transform_solutions(res, _is_physical; branches=1:1, realify=false)
                transform_solutions(res, slp_scalar; branches=1:1, realify=false)
                transform_solutions(res, "u1")
                certify_solutions!(res)
                show(IOBuffer(), res)
                eigvals!(Matrix{Float64}(undef, 2, 2))
                return res
            end

        ok = precompile(
            steady_state_pipeline,
            (
                HarmonicEquation{DifferentialEquation},
                OrderedDict{Num,Vector{Float64}},
                OrderedDict{Num,Float64},
                OrderedDict{Num,Any},
                OrderedDict{Num,Any},
                _Prob1,
                Vector{Vector{Float64}},
                _Res1,
                _SLPScalar,
                Num,
            ),
        )
        ok || @warn "cannot precompile steady_state_pipeline"
        precompile(Tuple{typeof(Symbolics.substitute_in_deriv),Num,Dict{Num,Float64}})
    end
end
