// ============================================================================
// Tests: Survey coverage monitor (survey_coverage.h): what the drones actually see, and what goes overdue
// Part of wf_tests (see test_framework.h for how to run one file or one test).
// ============================================================================
#include <algorithm>
#include <cmath>
#include <random>
#include <vector>

#include "distance_transform.h"
#include "fire_model.h"
#include "mission_controller.h"
#include "perimeter.h"
#include "survey_coverage.h"
#include "test_framework.h"

namespace {
    // Squared distance from q to segment a-b, written out independently of survey_coverage.cpp
    double refSegmentSq(double qx, double qy, Vec2 a, Vec2 b) {
        const double abx = b.x - a.x, aby = b.y - a.y, l2 = abx * abx + aby * aby;
        double t = l2 > 0 ? ((qx - a.x) * abx + (qy - a.y) * aby) / l2 : 0.0;
        t = std::clamp(t, 0.0, 1.0);
        const double dx = qx - (a.x + t * abx), dy = qy - (a.y + t * aby);
        return dx * dx + dy * dy;
    }

    // A plan whose zone map puts every cell of `band` in the inner band and every cell of `outer` in the outer
    // zone (cell lists in scan order, as the planner gives them)
    MissionPlan zonePlan(const GridSpec& g, std::vector<int> band, std::vector<int> outer) {
        MissionPlan p;
        p.zone.assign(g.count(), 0);
        std::sort(band.begin(), band.end());
        std::sort(outer.begin(), outer.end());
        for (int i : band) p.zone[static_cast<size_t>(i)] = 1;
        for (int i : outer) p.zone[static_cast<size_t>(i)] = 2;
        p.bandCells = band;
        p.outerCells = outer;
        return p;
    }

    // Every cell of a small grid
    std::vector<int> allCells(const GridSpec& g) {
        std::vector<int> v(g.count());
        for (size_t i = 0; i < v.size(); ++i) v[i] = static_cast<int>(i);
        return v;
    }
}

// ============================================================================
// Sensor footprint
// ============================================================================
// see() must stamp exactly the cells whose centre is within the radius of the segment: no more (it must not
// claim ground the sensor missed) and no fewer. Checked against a brute-force scan of the whole grid for random
// segments, including ones that run off the grid and zero-length ones (a drone holding position).
TEST(coverage_footprint_is_exactly_the_cells_within_range) {
    const GridSpec g{ 60, 40 };
    std::mt19937 rng(7);
    std::uniform_real_distribution<float> ux(-10.0f, 70.0f), uy(-10.0f, 50.0f), ur(0.5f, 12.0f);
    int mismatches = 0, stamped = 0;
    for (int trial = 0; trial < 200; ++trial) {
        const Vec2 a(ux(rng), uy(rng));
        const Vec2 b = trial % 5 == 0 ? a : Vec2(ux(rng), uy(rng));   // Every fifth: a point
        const float r = ur(rng);
        CoverageMonitor m(g);
        MissionPlan plan = zonePlan(g, allCells(g), {});
        m.planChanged(plan, 0.0);
        m.see(a, b, r, false, 100.0);
        // At t = 100 + limit, a cell seen at t = 100 is exactly at its limit (not overdue), while an unseen
        // cell has waited since joining at t = 0, 100 s too long (overdue)
        const double t = 100.0 + MAX_SWEEP_LAP_S;
        const CoverageSample s = m.measure(plan, t);
        long expectSeen = 0;
        for (int y = 0; y < g.height; ++y) {
            for (int x = 0; x < g.width; ++x) {
                const double d2 = refSegmentSq(x + 0.5, y + 0.5, a, b);
                // Cells within float rounding of the edge may go either way: leave them out of the count
                if (std::fabs(d2 - double(r) * r) < 1e-3) { ++expectSeen; continue; }
                expectSeen += d2 < double(r) * r ? 1 : 0;
            }
        }
        // All cells were in the band from t = 0, so every unseen cell is overdue at t
        const long seen = s.sweepCells - s.sweepOverdue;
        stamped += static_cast<int>(seen);
        // Allow only the boundary cells skipped above to differ
        long boundary = 0;
        for (int y = 0; y < g.height; ++y)
            for (int x = 0; x < g.width; ++x)
                boundary += std::fabs(refSegmentSq(x + 0.5, y + 0.5, a, b) - double(r) * r) < 1e-3 ? 1 : 0;
        if (seen > expectSeen || seen < expectSeen - boundary) ++mismatches;
        CHECK(s.sweepCells == static_cast<long>(g.count()));
    }
    CHECK(mismatches == 0);
    CHECK(stamped > 0);   // The trials did see something
}

// ============================================================================
// Overdue timing
// ============================================================================
// A cell is overdue only once MORE than the limit has passed since the later of its last sighting and its
// joining the zone. A cell seen at t is fine at t + limit and overdue just after.
TEST(coverage_overdue_after_the_limit_and_reset_by_a_pass) {
    const GridSpec g{ 30, 20 };
    const float limit = 600.0f;   // A short limit keeps the numbers readable
    CoverageMonitor m(g, limit, limit);
    const MissionPlan plan = zonePlan(g, allCells(g), {});
    m.planChanged(plan, 0.0);

    // Nothing seen yet: the clock runs from joining at t = 0
    CHECK(m.measure(plan, limit).sweepOverdue == 0);
    CHECK(m.measure(plan, limit + 5.0).sweepOverdue == static_cast<long>(g.count()));

    // A pass at t = 700 over the left half of the grid refreshes exactly those cells
    m.see(Vec2(7.5f, -5.0f), Vec2(7.5f, 25.0f), 7.5f, false, 700.0);   // Centres x = 0.5 .. 14.5 within 7.5
    const CoverageSample s = m.measure(plan, 705.0);
    CHECK(s.sweepOverdue == static_cast<long>(g.count()) - 15 * g.height);
    CHECK(m.measure(plan, 700.0 + limit).sweepOverdue == s.sweepOverdue);    // Still fine at exactly the limit
    CHECK(m.measure(plan, 705.0 + limit).sweepOverdue == static_cast<long>(g.count()));   // All overdue again
    CHECK(std::fabs(s.sweepPercent() - 50.0) < 1e-9);
}

// Ground that has just joined a zone gets a full limit's grace, however long ago the run started; ground that
// left a zone and came back starts its clock again; cells outside both zones are never counted.
TEST(coverage_clock_starts_when_a_cell_joins_its_zone) {
    const GridSpec g{ 20, 10 };
    const float limit = 600.0f;
    CoverageMonitor m(g, limit, limit);
    const std::vector<int> left = { 0, 1, 2 }, right = { 7, 8, 9 };

    MissionPlan p1 = zonePlan(g, left, {});
    m.planChanged(p1, 0.0);
    CHECK(m.measure(p1, 601.0).sweepOverdue == 3);

    // At t = 1000 the band moves: cells 7-9 join, cells 0-2 leave
    MissionPlan p2 = zonePlan(g, right, {});
    m.planChanged(p2, 1000.0);
    const CoverageSample s2 = m.measure(p2, 1500.0);
    CHECK(s2.sweepCells == 3);
    CHECK(s2.sweepOverdue == 0);                         // Joined at 1000: 500 s < limit
    CHECK(m.measure(p2, 1601.0).sweepOverdue == 3);

    // Cells 0-2 come back at t = 2000: their old clock (from t = 0) is forgotten
    MissionPlan p3 = zonePlan(g, { 0, 1, 2, 7, 8, 9 }, {});
    m.planChanged(p3, 2000.0);
    const CoverageSample s3 = m.measure(p3, 2100.0);
    CHECK(s3.sweepCells == 6);
    CHECK(s3.sweepOverdue == 3);                          // 7-9 are overdue (since 1000), 0-2 are not
    CHECK(s3.acoCells == 0);
}

// ============================================================================
// Roles and drone identity
// ============================================================================
// Sweep and ACO payloads look for different things, so an ACO drone flying over the inner band does not count
// as a sweep pass, and the reverse. Each role uses its own sensor radius (drone.h, sensorRadius) plus half a cell.
TEST(coverage_each_role_refreshes_only_its_own_zone) {
    const GridSpec g{ 120, 120 };
    const float limit = 600.0f;
    CoverageMonitor m(g, limit, limit);
    std::vector<int> band, outer;
    for (int i = 0; i < static_cast<int>(g.count()); ++i) (g.xOf(i) < 60 ? band : outer).push_back(i);
    const MissionPlan plan = zonePlan(g, band, outer);
    m.planChanged(plan, 0.0);

    Drone aco;
    aco.id = 1;
    aco.isACO = true;
    aco.pos = Vec2(30.5f, 60.5f);   // Over the band
    m.recordFrame({ aco }, 1000.0);
    const CoverageSample s = m.measure(plan, 1000.0 + 1.0);   // 1001 s after joining: all overdue unless seen
    CHECK(s.sweepOverdue == s.sweepCells);   // The ACO drone did not refresh the band...
    // ...but it did refresh the outer-zone cells within its (larger) radius, across the zone boundary
    CHECK(s.acoOverdue < s.acoCells);

    // A sweep drone at the same spot refreshes the band, within its own smaller radius only
    Drone sweep;
    sweep.id = 2;
    sweep.pos = aco.pos;
    m.recordFrame({ sweep }, 1000.0);
    const CoverageSample s2 = m.measure(plan, 1001.0);
    const long refreshed = s2.sweepCells - s2.sweepOverdue;
    const double r = SWEEP_SENSOR_RADIUS + 0.5;
    CHECK(refreshed > 0);
    CHECK(refreshed <= static_cast<long>(std::ceil(3.1416 * (r + 1) * (r + 1))));   // About one sweep disc
}

// recordFrame matches drones by id: the list may be reordered, grow or shrink between frames (CLAUDE.md: drones
// are found by role and id, never by position). A drone's swept segment runs from ITS last position.
TEST(coverage_frames_match_drones_by_id) {
    const GridSpec g{ 100, 20 };
    const float limit = 600.0f;
    CoverageMonitor m(g, limit, limit);
    const MissionPlan plan = zonePlan(g, allCells(g), {});
    m.planChanged(plan, 0.0);

    Drone d1, d2;
    d1.id = 10; d1.pos = Vec2(10.5f, 10.5f);
    d2.id = 20; d2.pos = Vec2(90.5f, 10.5f);
    m.recordFrame({ d1, d2 }, 100.0);
    // Next frame: both moved 20 cells towards the middle, and the list is in the other order
    d1.pos = Vec2(30.5f, 10.5f);
    d2.pos = Vec2(70.5f, 10.5f);
    m.recordFrame({ d2, d1 }, 105.0);

    // The cell row y = 10 between x = 10 and 30 and between 70 and 90 is seen; the middle (x = 31-69 beyond
    // the radius) is not. Had the drones been matched by list position, the segments would cross the middle.
    CoverageMonitor ref(g, limit, limit);
    ref.planChanged(plan, 0.0);
    const float r = SWEEP_SENSOR_RADIUS + 0.5f;
    ref.see(Vec2(10.5f, 10.5f), Vec2(30.5f, 10.5f), r, false, 105.0);
    ref.see(Vec2(90.5f, 10.5f), Vec2(70.5f, 10.5f), r, false, 105.0);
    CHECK(m.measure(plan, 700.0).sweepOverdue == ref.measure(plan, 700.0).sweepOverdue);
    CHECK(m.measure(plan, 700.0).sweepOverdue > 0);
}

// ============================================================================
// ACO tour reach
// ============================================================================
// Square tour round the middle of the grid: the share of outer-zone cells further than the radius from every
// leg, checked against a brute-force count.
TEST(coverage_aco_tour_reach_matches_brute_force) {
    const GridSpec g{ 80, 80 };
    MissionPlan plan = zonePlan(g, {}, allCells(g));
    plan.acoTour = { Vec2(20, 20), Vec2(60, 20), Vec2(60, 60), Vec2(20, 60) };
    const float r = 10.0f;
    long far = 0;
    for (int i : plan.outerCells) {
        const Vec2 c = g.centre(i);
        double best = 1e18;
        for (size_t k = 0; k < plan.acoTour.size(); ++k)
            best = std::min(best, refSegmentSq(c.x, c.y, plan.acoTour[k], plan.acoTour[(k + 1) % plan.acoTour.size()]));
        far += best > double(r) * r ? 1 : 0;
    }
    const double expect = 100.0 * far / plan.outerCells.size();
    CHECK(std::fabs(acoTourOutOfReachPercent(plan, g, r) - expect) < 1e-9);
    CHECK(expect > 0.0 && expect < 100.0);
    plan.acoTour.resize(1);   // No tour to speak of
    CHECK(acoTourOutOfReachPercent(plan, g, r) == 0.0);
}

// ============================================================================
// End to end
// ============================================================================
// The monitor on the benchmark's mission (grass, central ignition) for one simulated hour: no cell can be
// overdue before the limit has passed since the first plan, the counts follow the plan's zones, and the shares
// stay between 0 and 100 %.
SLOW_TEST(coverage_on_a_real_mission) {
    const GridSpec g{ 400, 300 };
    std::vector<Cell> cells(g.count());
    FireSimulation sim(g, cells);
    sim.ignite(g.index(g.width / 2, g.height / 2));
    DistanceTransform live(g, LIVE_EDT_RANGE, DistanceTransform::Mode::IncrementalClamped);
    Perimeter perim(g, sim.fireMask());
    MissionController mission(live, perim.distance(), Vec2(2.5f, g.height - 2.5f));
    CoverageMonitor monitor(g);

    const double frameS = SIM_MINUTES_PER_TICK * 60.0;
    double firstPlan = -1.0;
    bool sane = true, earlyOverdue = false, sawBand = false;
    for (int f = 0; f < 720; ++f) {   // One simulated hour
        const double t = (f + 1) * frameS;
        sim.step();
        sim.takeDirtyCells();
        if (sim.takeFireGrew()) {
            live.compute(sim.fireMask(), sim.fireBounds());
            perim.update(sim.fireMask(), sim.fireBounds());
            mission.markFireChanged();
        }
        mission.update();
        if (mission.takePlanChanged()) {
            monitor.planChanged(mission.plan(), t);
            if (firstPlan < 0) firstPlan = t;
        }
        monitor.recordFrame(mission.drones(), t);
        if ((f + 1) % 12 == 0 && firstPlan >= 0) {
            const CoverageSample s = monitor.measure(mission.plan(), t);
            sane = sane && s.sweepCells == static_cast<long>(mission.plan().bandCells.size())
                        && s.acoCells == static_cast<long>(mission.plan().outerCells.size())
                        && s.sweepPercent() >= 0 && s.sweepPercent() <= 100
                        && s.acoPercent() >= 0 && s.acoPercent() <= 100;
            sawBand = sawBand || s.sweepCells > 0;
            if (t - firstPlan <= MAX_SWEEP_LAP_S && (s.sweepOverdue > 0 || s.acoOverdue > 0)) earlyOverdue = true;
        }
    }
    CHECK(firstPlan >= 0);
    CHECK(sawBand);
    CHECK(sane);
    CHECK(!earlyOverdue);
}
