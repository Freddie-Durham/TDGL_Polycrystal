@testset "Definitions & Mode Strings" begin
    d = Dict(:a => 42, :b => 99)
    @test d(:a) == 42
    @test string(JcInitHold()) == "Initial Hold"
    @test string(JcJHold()) == "Hold at fixed J"
    @test string(JcDone()) == "Simulation Complete"
end

@testset "Interpolation & Logging Utilities" begin
    @test TDGL_Polycrystal.linear_interp(10.0, 20.0, 0.5) ≈ 15.0
    @test TDGL_Polycrystal.linear_interp(-1.0, 1.0, 0.0) ≈ -1.0
    @test TDGL_Polycrystal.linear_interp(-1.0, 1.0, 1.0) ≈ 1.0

    p_empty = TDGL_Polycrystal.verbose_prefix("")
    @test p_empty isa String
    p_ctx = TDGL_Polycrystal.verbose_prefix("B=0.1")
    @test occursin("B=0.1", p_ctx)

    redirect_stdout(devnull) do
        TDGL_Polycrystal.verbose_update(["line 1", "line 2"]; context="test_ctx")
    end
end


@testset "HDF5 Metadata, Data & Checkpointing I/O" begin
    mktempdir() do tmpdir
        jj = TDGL_Polycrystal.JosephsonJunction(2.0, 6)
        f_io, meta, s_α, s_β, s_mx, s_my = simulation_setup(
            1, jj, 1.0, GL, init_σ, norm_res, norm_mass, Ecrit, Jramp,
            2, 1, 8, 16, false, alphaN, betaN, 1.0, 1.0,
            JcFinder, 2, tol, "CPU", 1, 1e-4, 0.25, "RAMP_B")

        path = tmpdir * "/"
        name = "test_sim"
        filepath = path * name * ".h5"
        chk_file = path * name * "_chk.h5"

        # save_metadata & save_simdata
        save_metadata(path, name, meta, s_α, s_β, s_mx, s_my)
        @test isfile(filepath)
        header = ["Current", "Electric Field", "Magnetic Field"]
        save_simdata(path, name, [[1e-4, 2e-4], [1e-6, 2e-6], [0.25, 0.25]], header, 1.23)

        # 3D key_metadata (weights) and appending in save_data
        HDF5.h5open(filepath, "r+") do fid
            g3d = HDF5.create_group(fid, "grid3d")
            TDGL_Polycrystal.key_metadata(g3d, ones(Float32, 4, 4, 4), Dict("Test" => 1))
            dg = fid["data"]
            TDGL_Polycrystal.save_data(header, [[3e-4], [3e-6], [0.25]], dg)
            @test TDGL_Polycrystal.saved_rows(header, dg) == 3
        end

        # write_checkpoint & save_state overwrite
        f_io.j = 5e-4
        f_io.B_field = 0.25
        f_io.mode = JcJHold()
        f_io.curholdsteps = 7
        f_io.esum = 1.5e-5
        f_io.E_field = 2.5e-6
        TDGL_Polycrystal.write_checkpoint(f_io, chk_file, 2)
        @test isfile(chk_file)
        HDF5.h5open(chk_file, "r+") do fid
            TDGL_Polycrystal.save_state(f_io, fid["save_state"], f_io.j, f_io.B_field)
        end

        # sync_data_with_checkpoint: truncate 3 rows back to 2 rows stored in checkpoint
        TDGL_Polycrystal.sync_data_with_checkpoint(filepath, chk_file, "data", header)
        HDF5.h5open(filepath, "r") do fid
            @test TDGL_Polycrystal.saved_rows(header, fid["data"]) == 2
        end
        # Warning branch when actual < expected
        TDGL_Polycrystal.write_checkpoint(f_io, chk_file, 5)
        @test_logs (:warn, r"fewer rows") TDGL_Polycrystal.sync_data_with_checkpoint(filepath, chk_file, "data", header)

        # Restore into a fresh finder
        f_restored = TDGL_Polycrystal.new_finder(f_io, JcFinder, Ecrit, 2, 1, Jramp, 1e-4, 0.25, tol, 2, "CPU", 2, "RAMP_B")
        HDF5.h5open(chk_file, "r") do fid
            TDGL_Polycrystal.load_state!(f_restored, fid["save_state"])
        end
        @test data(TDGL_Polycrystal.state(f_restored).ψ) == data(TDGL_Polycrystal.state(f_io).ψ)
        @test data(TDGL_Polycrystal.state(f_restored).a) == data(TDGL_Polycrystal.state(f_io).a)
        @test data(TDGL_Polycrystal.state(f_restored).φ) == data(TDGL_Polycrystal.state(f_io).φ)
        @test f_restored.j ≈ 5e-4
        @test f_restored.B_field ≈ 0.25
        @test f_restored.mode == JcJHold()
        @test f_restored.curholdsteps == 7
        @test f_restored.esum ≈ 1.5e-5
        @test f_restored.E_field ≈ 2.5e-6

        # Restore Float64 checkpoint into Float32 storage_type finder (eltype conversion)
        f_s32, _, _, _, _, _ = simulation_setup(
            1, jj, 1.0, GL, init_σ, norm_res, norm_mass, Ecrit, Jramp,
            2, 1, 8, 16, false, alphaN, betaN, 1.0, 1.0,
            JcFinder, 2, tol, "CPU", 2, 1e-4, 0.25, "RAMP_B";
            storage_type=Float32)
        HDF5.h5open(chk_file, "r") do fid
            TDGL_Polycrystal.load_state!(f_s32, fid["save_state"])
        end
        @test data(TDGL_Polycrystal.state(f_s32).ψ) ≈ ComplexF32.(data(TDGL_Polycrystal.state(f_io).ψ))
        @test data(TDGL_Polycrystal.state(f_s32).a) ≈ Float32.(data(TDGL_Polycrystal.state(f_io).a))
        @test data(TDGL_Polycrystal.state(f_s32).φ) ≈ Float32.(data(TDGL_Polycrystal.state(f_io).φ))

        # Unknown mode warning and missing dataset error in load_state!
        HDF5.h5open(chk_file, "r+") do fid
            sg = fid["save_state"]
            HDF5.delete_attribute(sg, "Mode")
            HDF5.attributes(sg)["Mode"] = "UnknownMode"
        end
        HDF5.h5open(chk_file, "r") do fid
            @test_logs (:warn, r"Unknown mode") TDGL_Polycrystal.load_state!(f_restored, fid["save_state"])
        end
        HDF5.h5open(chk_file, "r+") do fid
            HDF5.delete_object(fid["save_state"], "ψ")
        end
        HDF5.h5open(chk_file, "r") do fid
            @test_throws ErrorException TDGL_Polycrystal.load_state!(f_restored, fid["save_state"])
        end

        # Coarse_To_Fine checkpointing: saves & restores stage, last_good_j, and host rollback snapshot
        f_c2f = TDGL_Polycrystal.new_finder(f_io, JcFinder, Ecrit, 20, 1, 0.025, 1e-4, 0.25, tol, 2, "CPU", 1, "COARSE_TO_FINE")
        f_c2f.mode = JcJHold()
        f_c2f.E_field = 0.0
        TDGL_Polycrystal.next_step!(f_c2f, f_c2f.ramp_method, TDGL_Polycrystal.system(f_c2f).p)
        @test f_c2f.ramp_method.mode.snapshot.valid
        c2f_chk = path * "c2f_chk.h5"
        TDGL_Polycrystal.write_checkpoint(f_c2f, c2f_chk, 10)
        HDF5.h5open(c2f_chk, "r") do fid
            @test haskey(fid["save_state"], "rollback")
            @test HDF5.read_attribute(fid["save_state"], "Ramp stage") == 1
        end

        f_c2f_res = TDGL_Polycrystal.new_finder(f_io, JcFinder, Ecrit, 20, 1, 0.025, 1e-4, 0.25, tol, 2, "CPU", 2, "COARSE_TO_FINE")
        HDF5.h5open(c2f_chk, "r") do fid
            TDGL_Polycrystal.load_state!(f_c2f_res, fid["save_state"])
        end
        @test f_c2f_res.ramp_method.mode.stage == 1
        @test f_c2f_res.ramp_method.mode.last_good_j ≈ 1e-4
        @test f_c2f_res.ramp_method.mode.snapshot.valid
        @test f_c2f_res.ramp_method.mode.snapshot.ψ == f_c2f.ramp_method.mode.snapshot.ψ
        @test f_c2f_res.ramp_method.mode.snapshot.a == f_c2f.ramp_method.mode.snapshot.a
        @test f_c2f_res.ramp_method.mode.snapshot.φ == f_c2f.ramp_method.mode.snapshot.φ

        # Float64 -> Float32 conversion of rollback snapshot on load_state!
        f_c2f_s32, _, _, _, _, _ = simulation_setup(
            1, jj, 1.0, GL, init_σ, norm_res, norm_mass, Ecrit, 0.025,
            20, 1, 8, 16, false, alphaN, betaN, 1.0, 1.0,
            JcFinder, 2, tol, "CPU", 2, 1e-4, 0.25, "COARSE_TO_FINE";
            storage_type=Float32)
        HDF5.h5open(c2f_chk, "r") do fid
            TDGL_Polycrystal.load_state!(f_c2f_s32, fid["save_state"])
        end
        @test f_c2f_s32.ramp_method.mode.snapshot.valid
        @test eltype(f_c2f_s32.ramp_method.mode.snapshot.ψ) == ComplexF32
        @test eltype(f_c2f_s32.ramp_method.mode.snapshot.a) == Float32

        # Once snapshot is cleared (final stage), checkpoint drops the rollback group
        TDGL_Polycrystal.clear_snapshot!(f_c2f.ramp_method.mode.snapshot)
        f_c2f.ramp_method.mode.stage = 3
        TDGL_Polycrystal.write_checkpoint(f_c2f, c2f_chk, 20)
        HDF5.h5open(c2f_chk, "r") do fid
            @test !haskey(fid["save_state"], "rollback")
            @test HDF5.read_attribute(fid["save_state"], "Ramp stage") == 3
        end
        HDF5.h5open(c2f_chk, "r") do fid
            TDGL_Polycrystal.load_state!(f_c2f_res, fid["save_state"])
        end
        @test f_c2f_res.ramp_method.mode.stage == 3
        @test !f_c2f_res.ramp_method.mode.snapshot.valid
    end
end

