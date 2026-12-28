// ============================================================================
// Survey coverage report (target wf_coverage): does the fleet see the ground as often as the plan says?
//
// Run:  ./build/wf_coverage [frames] [--freeze <frame>] [--weather <file>]
//         frames    frames to run (default 7200 = 10 simulated hours at 5 s per frame)
//         --freeze  the fire stops growing at this frame, so re-planning stops too (shows what the routes alone
//                   achieve, without re-plans disturbing them)
//
// The same headless mission as wf_bench: GR2 grass everywhere, one ignition at the centre of the grid, the
// launch point in the bottom-left corner, main.cpp's frame order. A CoverageMonitor (survey_coverage.h) watches
// it; nothing is changed by watching.
//
// Prints, for each simulated hour: the fleet, the longest planned sweep lap, and the average overdue share of the
// sweep band and of the ACO zone over that hour (sampled once a simulated minute). Then, over the whole run:
//  - how often a re-plan turned a sweep drone back (its first move after the re-plan more than 120 degrees off
//    its last move before it), which leaves the land it was heading for waiting;
//  - the share of the ACO zone out of sensor range of the planned tour (mean over the re-plans after hour 1);
//  - the closest any drone came to the fire, and to another drone away from the launch area.
// ============================================================================
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unordered_map>
#include <vector>
#include "distance_transform.h"
#include "fire_model.h"
#include "mission_controller.h"
#include "perimeter.h"
#include "survey_coverage.h"
#include "weather.h"

namespace {
    constexpr double FRAME_S = SIM_MINUTES_PER_TICK * 60.0;                        // Simulated seconds per frame
    constexpr int FRAMES_PER_MIN = static_cast<int>(60.0 / FRAME_S + 0.5);        // 12 at 5 s frames
    constexpr int FRAMES_PER_HOUR = 60 * FRAMES_PER_MIN;
    constexpr float CLOSE_PAIR = 3.0f;          // Two drones closer than 3 cells (30 m) count as a close pair
    constexpr float LAUNCH_AREA = 30.0f;        // Pairs within 30 cells (300 m) of the launch point are left out
}

int main(int argc, char** argv) {
    // --- Arguments ---
    int frames = 7200, freeze = -1;
    const char* weatherFile = nullptr;
    for (int i = 1; i < argc; ++i) {
        if (std::strcmp(argv[i], "--freeze") == 0 && i + 1 < argc) freeze = std::atoi(argv[++i]);
        else if (std::strcmp(argv[i], "--weather") == 0 && i + 1 < argc) weatherFile = argv[++i];
        else frames = std::atoi(argv[i]);
    }
    if (freeze < 0) freeze = frames;

    // config.h placeholders unless a scenario file replaces them (weather.h; same keys as the app's --weather)
    FireWeather weather = defaultWeather();
    if (weatherFile) {
        try {
            weather = loadWeatherFile(weatherFile);
        }
        catch (const WeatherFileError& e) {
            std::fprintf(stderr, "%s\n", e.what());
            return 1;
        }
    }

    // --- Set-up, as in wf_bench ---
    const GridSpec g{ GRID_WIDTH, GRID_HEIGHT };
    std::vector<Cell> cells(g.count());
    FireSimulation sim(g, cells, weather);
    sim.ignite(g.index(g.width / 2, g.height / 2));
    DistanceTransform live(g, LIVE_EDT_RANGE, DistanceTransform::Mode::IncrementalClamped);
    Perimeter perim(g, sim.fireMask());
    const Vec2 launch(2.5f, g.height - 2.5f);
    MissionController mission(live, perim.distance(), launch);
    CoverageMonitor monitor(g);

    // Hourly averages and whole-run figures
    double sweepSum = 0, acoSum = 0;
    int samples = 0;
    std::unordered_map<int, Vec2> lastStep;   // Each drone's move in the previous frame, by id
    int joins = 0, turnedBack = 0, reachPlans = 0;
    double reachSum = 0, nearestFire = 1e9, nearestPair = 1e9;
    long closePairs = 0;

    for (int f = 0; f < frames; ++f) {
        const double t = (f + 1) * FRAME_S;   // Time at the end of this frame

        // --- One frame, in main.cpp's order ---
        if (f < freeze) { sim.step(); sim.takeDirtyCells(); }
        if (sim.takeFireGrew()) {
            live.compute(sim.fireMask(), sim.fireBounds());
            perim.update(sim.fireMask(), sim.fireBounds());
            mission.markFireChanged();
        }
        std::unordered_map<int, Vec2> before;
        for (const Drone& d : mission.drones()) before[d.id] = d.pos;
        mission.update();
        const bool replanned = mission.takePlanChanged();
        const MissionPlan& plan = mission.plan();
        const std::vector<Drone>& drones = mission.drones();

        // --- Coverage: zones first (so cells joining now start their clock now), then what was seen ---
        if (replanned) {
            monitor.planChanged(plan, t);
            if (f >= FRAMES_PER_HOUR) {   // After the first hour, when the zone has its working size
                reachSum += acoTourOutOfReachPercent(plan, g, ACO_SENSOR_RADIUS + 0.5f);
                ++reachPlans;
            }
        }
        monitor.recordFrame(drones, t);

        // --- Turned back by a re-plan, and the closest approach to the fire ---
        for (const Drone& d : drones) {
            const auto b = before.find(d.id);
            const Vec2 step = b != before.end() ? d.pos - b->second : Vec2();
            const auto last = lastStep.find(d.id);
            if (replanned && !d.isACO && d.state == DroneState::Active && last != lastStep.end()) {
                const Vec2 u = last->second;
                const float len = std::sqrt((u.x * u.x + u.y * u.y) * (step.x * step.x + step.y * step.y));
                if (len > 1.0f) {
                    ++joins;
                    turnedBack += (u.x * step.x + u.y * step.y) / len < -0.5f ? 1 : 0;   // cos < -0.5: over 120 deg
                }
            }
            if (b != before.end()) lastStep[d.id] = step;
            const int cx = std::clamp(static_cast<int>(d.pos.x), 0, g.width - 1);
            const int cy = std::clamp(static_cast<int>(d.pos.y), 0, g.height - 1);
            nearestFire = std::min(nearestFire, std::sqrt(live.squaredDistance(g.index(cx, cy))));
        }

        // --- Close pairs, away from the launch area where drones leave and arrive together ---
        for (size_t i = 0; i < drones.size(); ++i) {
            if (sqDist(drones[i].pos, launch) < LAUNCH_AREA * LAUNCH_AREA) continue;
            for (size_t j = i + 1; j < drones.size(); ++j) {
                if (sqDist(drones[j].pos, launch) < LAUNCH_AREA * LAUNCH_AREA) continue;
                const double e = std::sqrt(sqDist(drones[i].pos, drones[j].pos));
                nearestPair = std::min(nearestPair, e);
                closePairs += e < CLOSE_PAIR ? 1 : 0;
            }
        }

        // --- Sample once a minute, report once an hour ---
        if ((f + 1) % FRAMES_PER_MIN == 0) {
            const CoverageSample s = monitor.measure(plan, t);
            sweepSum += s.sweepPercent();
            acoSum += s.acoPercent();
            ++samples;
        }
        if ((f + 1) % FRAMES_PER_HOUR == 0) {
            float lap = 0.0f;
            for (const float s : plan.sweepLapS) lap = std::max(lap, s);
            std::printf("hour %2d: %2d sweep + %d ACO drones, longest planned lap %4.1f min; "
                        "overdue: sweep band %4.1f %%, ACO zone %4.1f %%\n",
                        (f + 1) / FRAMES_PER_HOUR, mission.activeCount(false), mission.activeCount(true), lap / 60.0f,
                        samples ? sweepSum / samples : 0.0, samples ? acoSum / samples : 0.0);
            sweepSum = acoSum = 0;
            samples = 0;
        }
    }

    std::printf("sweep drones turned back by a re-plan: %d of %d (%.0f %%)\n", turnedBack, joins,
                joins ? 100.0 * turnedBack / joins : 0.0);
    std::printf("ACO zone out of sensor range of the planned tour: %.1f %% (mean of %d re-plans)\n",
                reachPlans ? reachSum / reachPlans : 0.0, reachPlans);
    std::printf("nearest any drone came to the fire: %.0f m (hard limit %.0f m)\n",
                nearestFire * SIM_CELL_SIZE_M, HARD_MIN_FIRE_DISTANCE * SIM_CELL_SIZE_M);
    std::printf("nearest two drones came (away from launch): %.1f m; pairs under %.0f m: %ld pair-frames\n",
                nearestPair * SIM_CELL_SIZE_M, CLOSE_PAIR * SIM_CELL_SIZE_M, closePairs);
    return 0;
}
