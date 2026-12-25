using Aqua

@testset "Aqua quality assurance" begin
    # Checks method ambiguities, undefined exports, stale and unbounded dependencies,
    # type piracy and project-file consistency.
    Aqua.test_all(Incertus; persistent_tasks = false)
end
