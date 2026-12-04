// Checks that the control loop does not allocate: after the first calls,
// Nmpc::compute() (linearisation, QP construction, interior-point solve) and
// RegulatedPurePursuit::compute() must not touch the heap. The global
// operator new is replaced by a counting version, so this test has its own
// main() and is not built with sanitizers.

#include <gtest/gtest.h>

#include <cstdlib>
#include <new>

#include "mpc/model.hpp"
#include "mpc/nmpc.hpp"
#include "mpc/pure_pursuit.hpp"

namespace {
bool g_counting = false;
long g_allocations = 0;

void* counted_alloc(std::size_t n)
{
    if (g_counting) {
        ++g_allocations;
    }
    if (void* p = std::malloc(n == 0 ? 1 : n)) {
        return p;
    }
    throw std::bad_alloc();
}

void* counted_aligned_alloc(std::size_t n, std::align_val_t align)
{
    if (g_counting) {
        ++g_allocations;
    }
    const auto a = static_cast<std::size_t>(align);
    const std::size_t size = ((n == 0 ? 1 : n) + a - 1) / a * a;
    if (void* p = std::aligned_alloc(a, size)) {
        return p;
    }
    throw std::bad_alloc();
}
}  // namespace

void* operator new(std::size_t n) { return counted_alloc(n); }
void* operator new[](std::size_t n) { return counted_alloc(n); }
void* operator new(std::size_t n, std::align_val_t a) { return counted_aligned_alloc(n, a); }
void* operator new[](std::size_t n, std::align_val_t a) { return counted_aligned_alloc(n, a); }
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, std::align_val_t) noexcept { std::free(p); }
void operator delete[](void* p, std::align_val_t) noexcept { std::free(p); }
void operator delete(void* p, std::size_t, std::align_val_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t, std::align_val_t) noexcept { std::free(p); }

namespace mpc {
namespace {

/// Drives the controller for `steps` periods on an ideal base and returns
/// the number of heap allocations made by compute() after `warmup` periods.
long allocations_in_loop(PathTracker& ctrl, int warmup, int steps)
{
    Pose pose{0.0, 0.05, 0.0};
    VelocityCommand odom;
    ctrl.reset(pose, odom);
    long count = 0;
    for (int i = 0; i < warmup + steps; ++i) {
        g_allocations = 0;
        g_counting = i >= warmup;
        const VelocityCommand cmd = ctrl.compute(pose, odom);
        g_counting = false;
        count += g_allocations;
        State x;
        x << pose.x, pose.y, pose.theta, cmd.v, cmd.w;
        x = discrete_step(x, Input::Zero(), 0.05);
        pose = Pose{x(IX), x(IY), wrap_angle(x(ITH))};
        odom = cmd;
    }
    return count;
}

Path test_path()
{
    Path path(0.0, 0.0, 0.0);
    path.straight(3.0).arc(0.6, kPi / 2).straight(2.0).arc(1.0, -kPi / 2).straight(3.0);
    return path;
}

TEST(NoAllocation, CounterSeesAllocations)
{
    // A direct call: compilers may elide a new-expression paired with its
    // delete, but not a call to the allocation function itself.
    g_allocations = 0;
    g_counting = true;
    void* p = ::operator new(64);
    g_counting = false;
    ::operator delete(p);
    EXPECT_EQ(g_allocations, 1);
}

TEST(NoAllocation, NmpcComputeDoesNotAllocate)
{
    const Path path = test_path();
    Nmpc mpc(NmpcConfig{}, path);
    EXPECT_EQ(allocations_in_loop(mpc, 2, 200), 0);
}

TEST(NoAllocation, PurePursuitComputeDoesNotAllocate)
{
    const Path path = test_path();
    RegulatedPurePursuit rpp(RppConfig{}, path);
    EXPECT_EQ(allocations_in_loop(rpp, 2, 200), 0);
}

}  // namespace
}  // namespace mpc

int main(int argc, char** argv)
{
    ::testing::InitGoogleTest(&argc, argv);
    return RUN_ALL_TESTS();
}
