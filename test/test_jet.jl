using JET
using DominguezGarcia2019
using Test

@testset "JET static analysis" begin
    JET.test_package(DominguezGarcia2019; target_modules = (DominguezGarcia2019,), toplevel_logger = nothing)
end
