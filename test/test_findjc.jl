@testset "Electric Field Calculation & Stepping" begin
    jj = TDGL_Polycrystal.JosephsonJunction(2.0, 6)
    f_2d, _, _, _, _, _ = simulation_setup(
        1, jj, 1.0, GL, init_σ, norm_res, norm_mass, 1e-3, 0.5,
        2, 1, 8, 16, false, alphaN, betaN, 1.0, 1.0,
        JcFinder, 2, tol, "CPU", 1, 1e-4, 0.1, "EXP_INCREASE")

    TDGL_Polycrystal.step!(f_2d)
    @test f_2d.E_field isa Float64
    @test f_2d.curholdsteps == 0
    @test f_2d.mode == JcJHold()

    # FP32 + W-cycle stepping
    f_2d_fp32, _, _, _, _, _ = simulation_setup(
        1, jj, 1.0, GL, init_σ, norm_res, norm_mass, 1e-3, 0.5,
        2, 1, 8, 16, false, alphaN, betaN, 1.0, 1.0,
        JcFinder, 2, tol, "CPU", 1, 1e-4, 0.1, "EXP_INCREASE";
        precision=:fp32, cycle=:w, presmooth=3, postsmooth=1)
    TDGL_Polycrystal.step!(f_2d_fp32)
    @test f_2d_fp32.E_field isa Float64
    @test f_2d_fp32.curholdsteps == 0
    @test f_2d_fp32.mode == JcJHold()
end

@testset "Ramp Modes & find_jc Execution" begin
    @test TDGL_Polycrystal.decode_method("EXP_INCREASE", 0.5) isa TDGL_Polycrystal.Exp_Increase
    @test TDGL_Polycrystal.decode_method("EXP_DECREASE", 0.5) isa TDGL_Polycrystal.Exp_Decrease
    @test TDGL_Polycrystal.decode_method("LIN_INCREASE", 0.5) isa TDGL_Polycrystal.Linear_Increase
    @test TDGL_Polycrystal.decode_method("RAMP_B", 0.5) isa TDGL_Polycrystal.Ramp_B
    @test TDGL_Polycrystal.decode_method("COARSE_TO_FINE", 0.5) isa TDGL_Polycrystal.Coarse_To_Fine{Float64}
    @test TDGL_Polycrystal.decode_method("COARSE_TO_FINE", Float32(0.5), Float32(0.025), Float32(1e-5)) isa TDGL_Polycrystal.Coarse_To_Fine{Float32}
    @test_throws ErrorException TDGL_Polycrystal.decode_method("INVALID", 0.5)

    jj = TDGL_Polycrystal.JosephsonJunction(2.0, 6)
    f_base, _, _, _, _, _ = simulation_setup(
        1, jj, 1.0, GL, init_σ, norm_res, norm_mass, 1e-3, 0.5,
        2, 1, 8, 16, false, alphaN, betaN, 1.0, 1.0,
        JcFinder, 2, tol, "CPU", 1, 1e-4, 0.1, "EXP_INCREASE")

    # 1. Exp_Increase
    f_exp = TDGL_Polycrystal.new_finder(f_base, JcFinder, 10.0, 2, 1, 0.5, 1e-3, 0.1, tol, 2, "CPU", 1, "EXP_INCREASE")
    f_exp.mode = JcJHold()
    f_exp.E_field = 0.0
    TDGL_Polycrystal.next_step!(f_exp, f_exp.ramp_method, TDGL_Polycrystal.system(f_exp).p)
    @test f_exp.j ≈ 1e-3 * 1.5
    f_exp.E_field = 20.0
    f_exp.curholdsteps = 2
    TDGL_Polycrystal.next_step!(f_exp, f_exp.ramp_method, TDGL_Polycrystal.system(f_exp).p)
    @test f_exp.mode == JcDone()

    # 2. Linear_Increase
    f_lin = TDGL_Polycrystal.new_finder(f_base, JcFinder, 10.0, 2, 1, 0.005, 1e-3, 0.1, tol, 2, "CPU", 1, "LIN_INCREASE")
    f_lin.mode = JcJHold()
    f_lin.E_field = 0.0
    TDGL_Polycrystal.next_step!(f_lin, f_lin.ramp_method, TDGL_Polycrystal.system(f_lin).p)
    @test f_lin.j ≈ 1e-3 + 0.005
    f_lin.E_field = 20.0
    f_lin.curholdsteps = 2
    TDGL_Polycrystal.next_step!(f_lin, f_lin.ramp_method, TDGL_Polycrystal.system(f_lin).p)
    @test f_lin.mode == JcDone()

    # 3. Exp_Decrease
    f_dec = TDGL_Polycrystal.new_finder(f_base, JcFinder, 1.0, 4, 1, 0.2, 1e-2, 0.1, tol, 2, "CPU", 1, "EXP_DECREASE")
    f_dec.mode = JcJHold()
    f_dec.curholdsteps = 4
    f_dec.esum = 10.0
    f_dec.E_field = 5.0
    TDGL_Polycrystal.next_step!(f_dec, f_dec.ramp_method, TDGL_Polycrystal.system(f_dec).p)
    @test f_dec.j ≈ 1e-2 * 0.8
    @test f_dec.mode == JcJHold()
    f_dec.curholdsteps = 4
    f_dec.esum = 0.1
    f_dec.E_field = 0.1
    TDGL_Polycrystal.next_step!(f_dec, f_dec.ramp_method, TDGL_Polycrystal.system(f_dec).p)
    @test f_dec.mode == JcDone()

    # 4. Ramp_B
    f_rb = TDGL_Polycrystal.new_finder(f_base, JcFinder, 1.0, 2, 1, 0.5, 1e-3, 1.5e-3, tol, 2, "CPU", 1, "RAMP_B")
    @test f_rb.B_field == 0.0
    f_rb.mode = JcJHold()
    TDGL_Polycrystal.next_step!(f_rb, f_rb.ramp_method, TDGL_Polycrystal.system(f_rb).p)
    @test f_rb.B_field ≈ 1e-3
    @test f_rb.mode == JcJHold()
    TDGL_Polycrystal.next_step!(f_rb, f_rb.ramp_method, TDGL_Polycrystal.system(f_rb).p)
    @test f_rb.B_field ≈ 2e-3
    @test f_rb.mode == JcInitHold()
    f_rb.mode = JcJHold()
    f_rb.E_field = 0.0
    TDGL_Polycrystal.next_step!(f_rb, f_rb.ramp_method, TDGL_Polycrystal.system(f_rb).p)
    @test f_rb.j ≈ 1e-3 * 1.5
    f_rb.E_field = 5.0
    f_rb.curholdsteps = 2
    TDGL_Polycrystal.next_step!(f_rb, f_rb.ramp_method, TDGL_Polycrystal.system(f_rb).p)
    @test f_rb.mode == JcDone()

    # 5. Coarse_To_Fine: stage transitions, host-RAM state rollback, snapshot cleanup, and J_init >= Jc edge case
    f_c2f = TDGL_Polycrystal.new_finder(f_base, JcFinder, 10.0, 20, 1, 0.025, 1e-3, 0.1, tol, 2, "CPU", 1, "COARSE_TO_FINE")
    cmode = f_c2f.ramp_method.mode
    @test cmode isa TDGL_Polycrystal.Coarse_To_Fine{Float64}
    @test length(cmode.coarse_relsteps) == 2
    @test cmode.coarse_relsteps[1] == 1.0
    @test cmode.coarse_relsteps[2] ≈ exp(sqrt(log(2.0) * log(1.025))) - 1.0
    @test cmode.stage == 1
    @test !cmode.snapshot.valid

    # Stage 1 pin: snapshots current state to host Vector and doubles J
    f_c2f.mode = JcJHold()
    st_c2f = TDGL_Polycrystal.state(f_c2f)
    data(st_c2f.ψ) .= ComplexF64(0.5, 0.25)
    data(st_c2f.a) .= 0.125
    data(st_c2f.φ) .= 0.0625
    f_c2f.E_field = 0.0
    TDGL_Polycrystal.next_step!(f_c2f, f_c2f.ramp_method, TDGL_Polycrystal.system(f_c2f).p)
    @test cmode.snapshot.valid
    @test cmode.snapshot.ψ isa Vector{ComplexF64}
    @test cmode.last_good_j ≈ 1e-3
    @test f_c2f.j ≈ 2e-3
    @test f_c2f.curholdsteps == 0

    # Mutate solver state to simulate coarse excursion above Jc, then trip Stage 1 (hold = 20*0.05/1.0 = 1)
    data(st_c2f.ψ) .= ComplexF64(-0.9, 0.1)
    data(st_c2f.a) .= 5.0
    data(st_c2f.φ) .= 3.0
    f_c2f.E_field = 20.0
    f_c2f.curholdsteps = 1
    TDGL_Polycrystal.next_step!(f_c2f, f_c2f.ramp_method, TDGL_Polycrystal.system(f_c2f).p)
    @test cmode.stage == 2
    @test cmode.snapshot.valid
    @test all(==(ComplexF64(0.5, 0.25)), data(st_c2f.ψ))
    @test all(==(0.125), data(st_c2f.a))
    @test all(==(0.0625), data(st_c2f.φ))
    @test f_c2f.j ≈ 1e-3 * (1.0 + cmode.coarse_relsteps[2])
    @test f_c2f.curholdsteps == 0

    # Stage 2 trip (hold = 20*0.10/1.0 = 2): rolls back, frees snapshot, enters final stage
    data(st_c2f.a) .= 7.0
    f_c2f.E_field = 20.0
    f_c2f.curholdsteps = 2
    TDGL_Polycrystal.next_step!(f_c2f, f_c2f.ramp_method, TDGL_Polycrystal.system(f_c2f).p)
    @test cmode.stage == 3
    @test !cmode.snapshot.valid
    @test isempty(cmode.snapshot.ψ) && isempty(cmode.snapshot.a) && isempty(cmode.snapshot.φ)
    @test all(==(0.125), data(st_c2f.a))
    @test f_c2f.j ≈ 1e-3 * 1.025
    @test f_c2f.curholdsteps == 0

    # Final stage behaves identically to Exp_Increase
    f_c2f.E_field = 0.0
    TDGL_Polycrystal.next_step!(f_c2f, f_c2f.ramp_method, TDGL_Polycrystal.system(f_c2f).p)
    @test f_c2f.j ≈ 1e-3 * 1.025^2
    f_c2f.E_field = 20.0
    f_c2f.curholdsteps = 20
    TDGL_Polycrystal.next_step!(f_c2f, f_c2f.ramp_method, TDGL_Polycrystal.system(f_c2f).p)
    @test f_c2f.mode == JcDone()

    # Coarse_To_Fine edge case: J_init >= Jc (never pins) does not reset curholdsteps
    f_c2f_hi = TDGL_Polycrystal.new_finder(f_base, JcFinder, 10.0, 20, 1, 0.025, 1e-3, 0.1, tol, 2, "CPU", 1, "COARSE_TO_FINE")
    f_c2f_hi.mode = JcJHold()
    f_c2f_hi.E_field = 20.0
    f_c2f_hi.curholdsteps = 1
    TDGL_Polycrystal.next_step!(f_c2f_hi, f_c2f_hi.ramp_method, TDGL_Polycrystal.system(f_c2f_hi).p)
    @test f_c2f_hi.ramp_method.mode.stage == 2
    @test f_c2f_hi.curholdsteps == 1
    @test f_c2f_hi.j ≈ 1e-3
    f_c2f_hi.curholdsteps = 2
    TDGL_Polycrystal.next_step!(f_c2f_hi, f_c2f_hi.ramp_method, TDGL_Polycrystal.system(f_c2f_hi).p)
    @test f_c2f_hi.ramp_method.mode.stage == 3
    @test f_c2f_hi.curholdsteps == 2
    f_c2f_hi.curholdsteps = 20
    TDGL_Polycrystal.next_step!(f_c2f_hi, f_c2f_hi.ramp_method, TDGL_Polycrystal.system(f_c2f_hi).p)
    @test f_c2f_hi.mode == JcDone()
    @test f_c2f_hi.j ≈ 1e-3

    # Coarse_To_Fine with large jrelstep falls back to 1 or 0 coarse stages
    @test length(TDGL_Polycrystal.Coarse_To_Fine(0.3, 1e-4).coarse_relsteps) == 1
    @test isempty(TDGL_Polycrystal.Coarse_To_Fine(0.5, 1e-4).coarse_relsteps)

    # 6. Full find_jc run with checkpointing & verbose output
    mktempdir() do tmpdir
        f_run = TDGL_Polycrystal.new_finder(f_base, JcFinder, -1.0, 1, 1, 0.1, 1e-3, 0.1, tol, 2, "CPU", 1, "EXP_INCREASE")
        data_file = joinpath(tmpdir, "run_data.h5")
        chk_file = joinpath(tmpdir, "run_chk.h5")
        header = ["Current", "Electric Field", "Magnetic Field"]
        HDF5.h5open(data_file, "w") do fid
            g = HDF5.create_group(fid, "data")
            HDF5.create_group(g, "0.1b data")
        end
        sim_data, timetaken = redirect_stdout(devnull) do
            find_jc(f_run, true; filepath=data_file, checkpoint_file=chk_file,
                    save_states=true, save_frequency=1, B=0.1, header=header,
                    verbose_context="test", report_period=2)
        end
        @test f_run.mode == JcDone()
        @test isfile(chk_file)
        @test timetaken >= 0.0
    end
end
