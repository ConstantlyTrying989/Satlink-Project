# Independent BPSK-over-AWGN Monte Carlo in Julia, used to cross-check the Python simulator.
# Run: julia --threads=auto julia/ber_mc.jl   (writes results/julia_bpsk_ber.csv)
using Random, Printf

function ber_bpsk(esn0_db::Float64, nsym::Int; seed::Int = 1)
    σ = sqrt(10.0^(-esn0_db / 10) / 2)
    nt = Threads.nthreads()
    errs = zeros(Int, nt)
    Threads.@threads for t in 1:nt
        rng = MersenneTwister(seed + t)
        e = 0
        for _ in 1:(nsym ÷ nt)
            b = rand(rng, Bool)
            y = (b ? 1.0 : -1.0) + σ * randn(rng)
            e += (y > 0) != b
        end
        errs[t] = e
    end
    return sum(errs) / ((nsym ÷ nt) * nt)
end

mkpath("results")
open("results/julia_bpsk_ber.csv", "w") do io
    println(io, "esn0_db,ber")
    for s in 0.0:1.0:10.0
        @printf(io, "%.1f,%.8e\n", s, ber_bpsk(s, 4_000_000))
    end
end
println("done")
