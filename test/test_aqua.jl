using Aqua
using DominguezGarcia2019
using Test

@testset "Aqua quality checks" begin
    Aqua.test_all(DominguezGarcia2019)
end
