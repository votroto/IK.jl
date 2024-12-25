using Test
using IK: lin_abs_angdiff_proxy

function test_abs_angdiff_proxy_is_order_preserving()
    x = rand()
    ys = sort(rand(10); by=abs)

    obj(z) = lin_abs_angdiff_proxy(cos(z), sin(z), x)
    @test issorted(x .+ ys; by=obj)
end

@testset "trig proxies" begin
    for i in 1:100
        test_abs_angdiff_proxy_is_order_preserving()
    end
end