#pragma once
#include <cstdint>
#include <unordered_map>
#include <vector>
#include "config.h"
#include "drone.h"
#include "grid.h"
#include "mission_types.h"
#include "types.h"

// ============================================================================
// Survey Coverage Monitor
// ============================================================================
// Measures what the drones actually see, as opposed to what the plan says they will see. The fleet is sized so
// that every sweep lap takes at most MAX_SWEEP_LAP_S and every point on the ACO tour is passed at least every
// ACO_REVISIT_S (both 20 minutes). Re-plans, rejoining a new route and the tour's shape can all leave ground
// unseen for longer than that, and the planner cannot tell; this monitor can.
//
// How it works:
//  - Each frame, every drone's move since the last frame is taken as a straight segment, and every cell whose
//    centre lies within the drone's sensor radius of it (plus half a cell, as LANE_COVER_RADIUS does: the
//    footprint reaches the cell) is stamped "seen now". Sweep drones stamp the sweep record and ACO drones the
//    ACO record, because the two payloads look for different things (drone.h, sensorRadius).
//  - After each re-plan, cells that have just joined the inner band (zone 1) or the outer zone (zone 2) start
//    their clock at that moment; cells that left a zone are forgotten. So a cell is never counted late merely
//    for having been in no zone before.
//  - A cell is OVERDUE when more than its zone's limit has passed since the later of its last sighting and the
//    moment it joined the zone. measure() reports the overdue share of each zone.
//
// It only reads the plan and the drone list, so it changes nothing in the simulation or the planner (the
// benchmark checksum is the same with or without it). It lives in wf_core so the app, the tests and the headless
// report (tools/coverage_report.cpp, target wf_coverage) all use the same definition.
// ============================================================================

// The overdue shares at one moment (see CoverageMonitor::measure)
struct CoverageSample {
    double timeS = 0.0;            // Simulated time of the sample, seconds
    long sweepCells = 0;           // Inner-band cells counted (those with a start time)
    long sweepOverdue = 0;         // ...of which overdue (unseen by a sweep drone for over MAX_SWEEP_LAP_S)
    long acoCells = 0;             // Outer-zone cells counted
    long acoOverdue = 0;           // ...of which overdue (unseen by an ACO drone for over ACO_REVISIT_S)

    // Overdue shares in percent (0 when the zone is empty)
    double sweepPercent() const { return sweepCells > 0 ? 100.0 * sweepOverdue / sweepCells : 0.0; }
    double acoPercent() const { return acoCells > 0 ? 100.0 * acoOverdue / acoCells : 0.0; }
};

class CoverageMonitor {
public:
    // Monitor for grid `grid`. sweepLimitS / acoLimitS: how long a cell of each zone may go unseen before it
    // counts as overdue (defaults: the limits the fleet is sized for, config.h).
    explicit CoverageMonitor(const GridSpec& grid, float sweepLimitS = MAX_SWEEP_LAP_S,
                             float acoLimitS = ACO_REVISIT_S);

    // Call after every re-plan (MissionController::takePlanChanged), with the new plan and the simulated time:
    // cells that joined a zone start their clock now, cells that left one are dropped.
    void planChanged(const MissionPlan& plan, double timeS);

    // Call once per frame after the drones have moved: stamps the cells each drone's sensor swept since the
    // previous call. A drone not seen before (just launched) stamps a disc at its position. Drones are matched
    // by id, never by their place in the list (the fleet grows and shrinks).
    void recordFrame(const std::vector<Drone>& drones, double timeS);

    // Marks as seen every cell whose centre is within `radius` (cells) of the segment a-b, in the sweep
    // record (aco = false) or the ACO record. recordFrame uses it; exposed for tests.
    void see(Vec2 a, Vec2 b, float radius, bool aco, double timeS);

    // The overdue cells of each zone of `plan` (the plan last passed to planChanged) at time timeS
    CoverageSample measure(const MissionPlan& plan, double timeS) const;

    const GridSpec& grid() const { return grid_; }

private:
    // One zone's record: when each cell was last seen, and when it joined the zone (NOT_IN_ZONE = not in it)
    struct ZoneRecord {
        std::vector<float> seen;     // Simulated seconds, NEVER_SEEN until a drone has seen the cell
        std::vector<float> joined;   // Simulated seconds, NOT_IN_ZONE while the cell is outside the zone
        std::vector<int> members;    // The zone's cells at the last planChanged (the plan's cell list)
    };
    static constexpr float NEVER_SEEN = -1.0f;
    static constexpr float NOT_IN_ZONE = -1.0f;

    // Brings one record's join times up to date with the plan: `cells` is the zone's cell list (bandCells or
    // outerCells) and `code` its value in the plan's zone map (1 = band, 2 = outer zone)
    static void updateJoined(ZoneRecord& rec, const std::vector<std::uint8_t>& zone, std::uint8_t code,
                             const std::vector<int>& cells, float t);
    // Counts the overdue cells of one zone
    static void countOverdue(const ZoneRecord& rec, const std::vector<int>& cells, float limitS, float t,
                             long& counted, long& overdue);

    GridSpec grid_;
    float sweepLimitS_, acoLimitS_;
    ZoneRecord sweep_, aco_;
    std::unordered_map<int, Vec2> lastPos_;   // Each drone's position at the previous recordFrame, by id
};

// Share (percent) of the plan's outer zone further than `radius` from every leg of its planned ACO tour, i.e.
// ground no ACO drone on the tour can see however many fly it. 0 when the tour has fewer than two points or the
// zone is empty. Costs (outer cells x tour legs), so call it once per re-plan at most.
double acoTourOutOfReachPercent(const MissionPlan& plan, const GridSpec& grid, float radius);
