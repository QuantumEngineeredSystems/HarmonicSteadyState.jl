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
                sols_1d::Vector{Vector{Vector{ComplexF64}}},
                classes_1d::Dict{String,Vector{BitVector}},
                res::_Res1,
                slp_scalar::_SLPScalar,
                sym_map_slp::Dict{Symbol,SLP.Expression},
                sym::Num,
                ex::Expr,
                s::Symbol,
            ) -> begin
                raw_swept[sym] = range(0.0, 1.0, 2)
                raw_fixed[sym] = 1.0
                swept[sym] = Vector{Float64}(range(0.0, 1.0, 2))
                fixed[sym] = 1.0
                collect(keys(swept))
                collect(keys(fixed))
                _build_parameter_grid(swept, fixed, Int[1])
                HC_wrapper._number_to_hc_expr(1)
                HC_wrapper._number_to_hc_expr(1.0)
                HC_wrapper._number_to_hc_expr(1 // 2)
                _number_to_slp(1)
                _number_to_slp(1.0)
                _number_to_slp(1 // 2)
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
                r0 = Result(
                    sols_1d,
                    swept,
                    fixed,
                    prob,
                    classes_1d,
                    zeros(Int64, 1),
                    prob.jacobian,
                    DEFAULT_SEED,
                )
                _sort_solutions!(res, :nearest, false)
                _classify_default!(res)
                transform_solutions(res, _is_physical; branches=1:1, realify=false)
                _try_ast_to_slp(ex, sym_map_slp)
                _try_ast_to_slp(s, sym_map_slp)
                _ast_has_complex(ex)
                _ast_has_complex(s)
                transform_solutions(res, "sqrt(u1^2 + v1^2)")
                transform_solutions(res, slp_scalar)
                transform_solutions(res, slp_scalar; branches=1:1, realify=false)
                transform_solutions(res, slp_scalar; branches=1:1, realify=true)
                show(IOBuffer(), r0)
                return r0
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
                Vector{Vector{Vector{ComplexF64}}},
                Dict{String,Vector{BitVector}},
                _Res1,
                _SLPScalar,
                Dict{Symbol,SLP.Expression},
                Num,
                Expr,
                Symbol,
            ),
        )
        ok || @warn "cannot precompile steady_state_pipeline"
    end
end
