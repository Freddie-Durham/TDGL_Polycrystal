abstract type RampMode end

struct Exp_Increase <: RampMode end
struct Exp_Decrease <: RampMode end
struct Linear_Increase <: RampMode end

struct Ramp_B{R} <: RampMode
    B_final::R
    B_ramp::R
end

function decode_method(method::String, B::R) where {R}
    if uppercase(method) == "EXP_INCREASE"
        return Exp_Increase()
    elseif uppercase(method) == "EXP_DECREASE"
        return Exp_Decrease()
    elseif uppercase(method) == "LIN_INCREASE"
        return Linear_Increase()
    elseif uppercase(method) == "RAMP_B"
        return Ramp_B(B, R(1e-3))
    else
        error("Unknown ramp method: $method")
    end
end

struct Ramp_Method{T<:RampMode, R}
    J_init::R
    J_relstep::R
    E_crit::R
    Init_Hold_Time::Int64
    J_Hold_Time::Int64
    mode::T
end

"wrapper around the london multigrid solver for determining the critical current density"
mutable struct JcFinder{N, R, VR, S<:ImplicitLondonMultigridSolver, T} <: Finder
    solver::S
    mode::JcMode
    curholdsteps::Int64
    ramp_method::Ramp_Method{T, R}
    j::R
    E_field::R
    esum::R
    δda_rhs::RectPrimalForm1Data{N, R, VR}
    B_field::R
end

"constructor for JcFinder. Does not initialise BCs"
function JcFinder(solver::ImplicitLondonMultigridSolver, ecrit, initholdtime, jholdtime, jinit, jrelstep, b_field, method)
    sys = MulTDGL.system(solver)
    st = MulTDGL.state(solver)
    R = typeof(sys.p.k)

    mode = JcInitHold()
    curholdsteps = 0
    e_field = zero(R)
    esum = zero(R)
    δda_rhs = MulTDGL.similar(st.a)
    data(δda_rhs) .= zero(R)

    decoded_method = decode_method(method, R(b_field))
    ramp_method = Ramp_Method(R(jinit), R(jrelstep), R(ecrit), initholdtime, jholdtime, decoded_method)

    B_field = decoded_method isa Ramp_B ? zero(R) : R(b_field)

    JcFinder(solver,
               mode,
               curholdsteps,
               ramp_method,
               ramp_method.J_init,
               e_field,
               esum,
               δda_rhs,
               B_field)
end

function next_step!(finder, ramp::Ramp_Method{<:Ramp_B, R}, parameters) where {R}
    if finder.B_field < ramp.mode.B_final
        finder.B_field += ramp.mode.B_ramp
        apply_B_field!(finder, finder.B_field)

        # return to holding once B field has ramped
        if finder.B_field >= ramp.mode.B_final
            finder.mode = JcInitHold()
        end
    else
        if finder.E_field < ramp.E_crit
            finder.curholdsteps = 0
            finder.j *= R(1 + ramp.J_relstep)
        elseif finder.curholdsteps >= ramp.J_Hold_Time / parameters.k
            finder.curholdsteps = 0
            finder.mode = JcDone()
        end
    end
end

function next_step!(finder, ramp::Ramp_Method{Exp_Increase, R}, parameters) where {R}
    if finder.E_field < ramp.E_crit
        finder.curholdsteps = 0
        finder.j *= R(1 + ramp.J_relstep)
    elseif finder.curholdsteps >= ramp.J_Hold_Time / parameters.k
        finder.curholdsteps = 0
        finder.mode = JcDone()
    end
end

function next_step!(finder, ramp::Ramp_Method{Linear_Increase, R}, parameters) where {R}
    if finder.E_field < ramp.E_crit
        finder.curholdsteps = 0
        finder.j += ramp.J_relstep
    elseif finder.curholdsteps >= ramp.J_Hold_Time / parameters.k
        finder.curholdsteps = 0
        finder.mode = JcDone()
    end
end

function next_step!(finder, ramp::Ramp_Method{Exp_Decrease, R}, parameters) where {R}
    #wait for equilibrium after changing J
    half_total_steps = round(Int,ramp.J_Hold_Time / (2 * parameters.k))
    
    #start recording E field after half the hold time
    if finder.curholdsteps > half_total_steps
        finder.esum += finder.E_field

        #after full hold time, check average E field vs E crit
        if finder.curholdsteps >= ramp.J_Hold_Time / parameters.k
            if abs(finder.esum) > ramp.E_crit * half_total_steps
                finder.j *= R(1 - ramp.J_relstep)
            else
                finder.mode = JcDone()
            end
            finder.curholdsteps = 0
            finder.esum = zero(R)
        end
    end
end

"Run simulation for a given B field. Ramp from J_init until E crit is exceeded"
function step!(finder::JcFinder{N, R}) where {N, R}
    sys = system(finder)
    parameters = sys.p

    jc_bcs!(finder, sys)
    current_array = zeros(R, N)
    current_array[1] = finder.j
    applied_current = NTuple{N, R}(current_array)

    #call london multigrid
    step_data = MulTDGL.step!(finder.solver, finder.δda_rhs, applied_current) 
    
    finder.E_field = step_data.e[1]
    finder.curholdsteps += 1

    if finder.mode == JcInitHold()
        if finder.curholdsteps >= finder.ramp_method.Init_Hold_Time / parameters.k
            finder.curholdsteps = 0
            finder.mode = JcJHold()
        end
    elseif finder.mode == JcJHold()
       next_step!(finder, finder.ramp_method, parameters)
    end
end

"Run stepping code and record electric field, current and time taken"
function find_jc(f_jc::JcFinder{N, R}, verbose::Bool=true;
    filepath="", checkpoint_file="", save_states=false, save_frequency=10_000, B = 0.0, header=[],
    verbose_context="", report_period=1) where {N, R}

    current = Vector{R}([])
    b_field = Vector{R}([])
    e_field = Vector{R}([])

    starttime = time()
    count = 0
    data_path = "data/$(B)b data"
    if save_states
        # drop any rows saved after the checkpoint we (may have) resumed from
        sync_data_with_checkpoint(filepath, checkpoint_file, data_path, header)
    end
    while f_jc.mode != JcDone()
        count += 1
        push!(b_field, f_jc.B_field)
        push!(current, f_jc.j)
        push!(e_field, f_jc.E_field)
        if verbose && (count % report_period == 0)
            step_time = @elapsed step!(f_jc)
            verbose_update([
                "Step time = $(step_time)",
                "Time taken = $(time() - starttime)",
                "Current = $(f_jc.j)",
                "Electric Field = $(f_jc.E_field)",
                "Magnetic Field = $(f_jc.B_field)",
            ]; context=verbose_context)
        else
            step!(f_jc)
        end

        if save_states && (count % save_frequency == 0)
            if verbose
                verbose_update(["Saving state at step $count"]; context=verbose_context)
            end

            # Both files are replaced atomically, data file first. A kill at any point
            # leaves consistent files; extra data rows (kill between the two updates)
            # are removed by sync_data_with_checkpoint when the job resumes.
            data_rows = atomic_h5_update(filepath) do fid
                data_group = fid[data_path]
                save_data(header, [current, e_field, b_field], data_group)
                saved_rows(header, data_group)
            end
            write_checkpoint(f_jc, checkpoint_file, data_rows)

            current = Vector{R}([])
            e_field = Vector{R}([])
            b_field = Vector{R}([])
        end
    end
    timetaken = time() - starttime
    return [current, e_field, b_field], timetaken
end