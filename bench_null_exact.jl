# Time "null-exact" on the first 2,000 peptides with whichever copy of BulkLMM the environment variable
# BULKLMM_PATH points to: the published v1.3.0 or the fork. No covariates, as in the draft's benchmark.
using Pkg; Pkg.activate(temp = true; io = devnull); Pkg.develop(path = ENV["BULKLMM_PATH"]; io = devnull)
using BulkLMM, LinearAlgebra
prepared = joinpath(@__DIR__, "data", "prepared")
read_matrix(file, rows, cols) = (A = Array{Float64}(undef, rows, cols); read!(joinpath(prepared, file), A); A)
peptide_levels = read_matrix("pheno.f64", 265, 32445)[:, 1:2000]
genotypes = read_matrix("geno.f64", 265, 2691)
kinship = calcKinship(read_matrix("geno_all.f64", 265, 21056))
bulkscan(peptide_levels[:, 1:24], genotypes, kinship; method = "null-exact")   # compile
seconds = @elapsed out = bulkscan(peptide_levels, genotypes, kinship; method = "null-exact")
println(ENV["BULKLMM_PATH"], ": null-exact, 2,000 peptides x 2,691 markers, ", Threads.nthreads(), " threads: ", round(seconds, digits = 1), " s; LOD checksum ", round(sum(out.L), digits = 3))
