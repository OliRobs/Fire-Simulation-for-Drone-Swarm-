#include "survey_coverage.h"
#include <algorithm>
#include <cmath>
#include <initializer_list>

// ============================================================================
// Survey Coverage Monitor (see survey_coverage.h for what it measures and why)
// ============================================================================

namespace {
    // Squared distance from point q to the segment a-b (a point when a == b)
    float segmentSq(Vec2 q, Vec2 a, Vec2 b) {
        const Vec2 ab = b - a, aq = q - a;
        const float l2 = ab.x * ab.x + ab.y * ab.y;
        const float t = l2 > 0.0f ? std::clamp((aq.x * ab.x + aq.y * ab.y) / l2, 0.0f, 1.0f) : 0.0f;
        return sqDist(q, a + ab * t);
    }
}

// ----------------------------------------------------------------------------
// Construction
// ----------------------------------------------------------------------------
// Both records start empty: no cell seen, no cell in a zone (so nothing can be overdue until the first plan).
CoverageMonitor::CoverageMonitor(const GridSpec& grid, float sweepLimitS, float acoLimitS)
    : grid_(grid), sweepLimitS_(sweepLimitS), acoLimitS_(acoLimitS) {
    for (ZoneRecord* rec : { &sweep_, &aco_ }) {
        rec->seen.assign(grid.count(), NEVER_SEEN);
        rec->joined.assign(grid.count(), NOT_IN_ZONE);
    }
}

// ----------------------------------------------------------------------------
// Zone Membership After a Re-plan
// ----------------------------------------------------------------------------
// A cell's clock starts when it joins the zone, so ground that the perimeter has only just brought into the
// survey is given a full limit's grace rather than counted late at once. A cell that stays in its zone keeps
// its join time; one that leaves is reset, so if it comes back later its clock starts again then.
//
// Only the zone's old and new cells are visited (the previous plan's cell list and this plan's), never the
// whole grid: a cell in neither list was outside the zone before and is outside it now, so its join time is
// already NOT_IN_ZONE and would not change. That keeps a re-plan's extra cost at the zones' size (a few hundred
// thousand cells) instead of two passes over the 1.2 million cells of the grid.
void CoverageMonitor::planChanged(const MissionPlan& plan, double timeS) {
    requireGridSize(plan.zone, grid_, "CoverageMonitor plan zone");
    const float t = static_cast<float>(timeS);
    updateJoined(sweep_, plan.zone, 1, plan.bandCells, t);
    updateJoined(aco_, plan.zone, 2, plan.outerCells, t);
}

void CoverageMonitor::updateJoined(ZoneRecord& rec, const std::vector<std::uint8_t>& zone, std::uint8_t code,
                                   const std::vector<int>& cells, float t) {
    // Cells that have left the zone since the last plan: forget their clock
    for (const int i : rec.members) {
        if (zone[static_cast<size_t>(i)] != code) rec.joined[static_cast<size_t>(i)] = NOT_IN_ZONE;
    }
    // Cells in the zone now: those that have just joined start their clock
    for (const int i : cells) {
        if (rec.joined[static_cast<size_t>(i)] == NOT_IN_ZONE) rec.joined[static_cast<size_t>(i)] = t;
    }
    rec.members = cells;
}

// ----------------------------------------------------------------------------
// Sensor Footprint
// ----------------------------------------------------------------------------
// Stamps every cell whose centre is within `radius` of the segment a-b. Only the segment's bounding box (grown by
// the radius and clipped to the grid) is visited, so the cost is the footprint's area, not the grid's.
void CoverageMonitor::see(Vec2 a, Vec2 b, float radius, bool aco, double timeS) {
    std::vector<float>& seen = aco ? aco_.seen : sweep_.seen;
    const float t = static_cast<float>(timeS);
    const float r2 = radius * radius;
    const int x0 = std::max(0, static_cast<int>(std::floor(std::min(a.x, b.x) - radius)));
    const int x1 = std::min(grid_.width - 1, static_cast<int>(std::floor(std::max(a.x, b.x) + radius)));
    const int y0 = std::max(0, static_cast<int>(std::floor(std::min(a.y, b.y) - radius)));
    const int y1 = std::min(grid_.height - 1, static_cast<int>(std::floor(std::max(a.y, b.y) + radius)));
    for (int y = y0; y <= y1; ++y) {
        for (int x = x0; x <= x1; ++x) {
            if (segmentSq(Vec2(x + 0.5f, y + 0.5f), a, b) <= r2) seen[static_cast<size_t>(grid_.index(x, y))] = t;
        }
    }
}

// ----------------------------------------------------------------------------
// One Frame of Flying
// ----------------------------------------------------------------------------
// A drone flies at DRONE_SPEED_MPS (16.5 m/s, so 82.5 m in a 5 s frame), so its path within one frame is taken as
// the straight line from its last position. That cuts lane-end corners very slightly; with the fire held still
// the sweep band reads 0 % overdue, so the effect is negligible. Every drone counts, including those returning
// home: their sensors still see. Drones that have left the list (retired) are forgotten.
void CoverageMonitor::recordFrame(const std::vector<Drone>& drones, double timeS) {
    std::unordered_map<int, Vec2> now;
    now.reserve(drones.size());
    for (const Drone& d : drones) {
        const auto it = lastPos_.find(d.id);
        const Vec2 from = it != lastPos_.end() ? it->second : d.pos;   // New drone: a disc at its position
        see(from, d.pos, sensorRadius(d) + 0.5f, d.isACO, timeS);
        now[d.id] = d.pos;
    }
    lastPos_.swap(now);
}

// ----------------------------------------------------------------------------
// Overdue Shares
// ----------------------------------------------------------------------------
// Walks the plan's cell lists (bandCells, outerCells), so it costs the zones' size, not the grid's. Cells without
// a join time (in the plan but planChanged not yet called with it) are left out rather than guessed at.
CoverageSample CoverageMonitor::measure(const MissionPlan& plan, double timeS) const {
    CoverageSample s;
    s.timeS = timeS;
    const float t = static_cast<float>(timeS);
    countOverdue(sweep_, plan.bandCells, sweepLimitS_, t, s.sweepCells, s.sweepOverdue);
    countOverdue(aco_, plan.outerCells, acoLimitS_, t, s.acoCells, s.acoOverdue);
    return s;
}

void CoverageMonitor::countOverdue(const ZoneRecord& rec, const std::vector<int>& cells, float limitS, float t,
                                   long& counted, long& overdue) {
    for (const int i : cells) {
        const float joined = rec.joined[static_cast<size_t>(i)];
        if (joined == NOT_IN_ZONE) continue;
        ++counted;
        // The clock runs from the later of the last sighting and joining (never seen: from joining)
        const float since = std::max(rec.seen[static_cast<size_t>(i)], joined);
        if (t - since > limitS) ++overdue;
    }
}

// ----------------------------------------------------------------------------
// Ground Out of Reach of the ACO Tour
// ----------------------------------------------------------------------------
// The ACO fleet is sized on how often the tour is flown, so it cannot see ground that lies too far from the tour
// line itself: adding drones on the same line never reaches it. This is that share, for the tour as planned.
double acoTourOutOfReachPercent(const MissionPlan& plan, const GridSpec& grid, float radius) {
    const std::vector<Vec2>& tour = plan.acoTour;
    if (tour.size() < 2 || plan.outerCells.empty()) return 0.0;
    const float r2 = radius * radius;
    long far = 0;
    for (const int i : plan.outerCells) {
        const Vec2 c = grid.centre(i);
        bool reached = false;
        for (size_t k = 0; k < tour.size() && !reached; ++k) {   // Closed tour: last leg returns to the start
            reached = segmentSq(c, tour[k], tour[(k + 1) % tour.size()]) <= r2;
        }
        far += reached ? 0 : 1;
    }
    return 100.0 * static_cast<double>(far) / static_cast<double>(plan.outerCells.size());
}
