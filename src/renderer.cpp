#include "renderer.h"
#include "wind_overlay.h"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>

namespace {
    // Color scheme for different drone mission path types
    const sf::Color kAcoColour(255, 80, 255);   // Magenta for ACO outer perimeter tour drones
    const sf::Color kReturningColour(170, 170, 170); // Grey for retired drones flying home

    // Colour of one sweep drone's sector (tint, sector borders and its route), picked by drone id so a drone
    // keeps its colour from one plan to the next. Ten well-separated hues; ids beyond that repeat them.
    sf::Color sectorColour(int droneId) {
        static const sf::Color palette[10] = {
            { 66, 133, 244 }, { 52, 168, 83 }, { 251, 188, 5 }, { 171, 71, 188 }, { 0, 172, 193 },
            { 255, 112, 67 }, { 124, 179, 66 }, { 236, 64, 122 }, { 92, 107, 192 }, { 141, 110, 99 } };
        return palette[(droneId % 10 + 10) % 10];
    }
}

// ============================================================================
// Real-time Visual Renderer (SFML Graphics Engine)
//
// Visualizes:
// 1. Terrain elevation shading and dynamic wildfire combustion states.
// 2. Dynamic containment perimeter rings (cyan).
// 3. Voronoi sector boundaries, standoff safety zones, and outer search limits.
// 4. Multi-drone positions, sensor range radii, and active flight paths.
// ============================================================================
Renderer::Renderer(const GridSpec& spec, const std::vector<std::uint8_t>& terrainShade)
    : W_(spec.width), H_(spec.height),
    window_(sf::VideoMode(W_ * CELL_SIZE, H_ * CELL_SIZE),
        "2D Wildfire Simulator (Rothermel, LANDFIRE) - wheel: zoom, right-drag: pan, F: frame fire"),
    terrainShade_(terrainShade),
    pixels_(static_cast<size_t>(W_)* H_ * 4, 255),       // RGBA primary grid buffer
    overlayPixels_(static_cast<size_t>(W_)* H_ * 4, 0),   // RGBA mission overlay buffer
    marker_(3.0f), sensor_(SWEEP_SENSOR_RADIUS* CELL_SIZE), body_(5.0f),
    view_(static_cast<float>(W_ * CELL_SIZE), static_cast<float>(H_ * CELL_SIZE)) {
    window_.setFramerateLimit(30); // Cap frame rate to 30 FPS

    // Create primary terrain & fire texture/sprite mapped to grid dimensions
    texture_.create(W_, H_);
    texture_.update(pixels_.data());
    sprite_.setTexture(texture_);
    sprite_.setScale(static_cast<float>(CELL_SIZE), static_cast<float>(CELL_SIZE));

    // Create mission overlay texture/sprite (Voronoi borders, boundaries)
    overlayTex_.create(W_, H_);
    // Start fully transparent (a new texture's contents are undefined). After this, setMissionVisuals()
    // only re-uploads the rows a plan changes.
    overlayTex_.update(overlayPixels_.data());
    overlaySprite_.setTexture(overlayTex_);
    overlaySprite_.setScale(static_cast<float>(CELL_SIZE), static_cast<float>(CELL_SIZE));

    // Configure shape graphics for POI markers, drone sensors, and drone bodies
    marker_.setOrigin(3.0f, 3.0f);
    // Sensor circle: its radius and origin are set per drone when drawn (each role has its own payload radius)
    sensor_.setFillColor(sf::Color::Transparent);
    sensor_.setOutlineThickness(1.0f);
    body_.setOrigin(5.0f, 5.0f);
    body_.setOutlineColor(sf::Color::White);
    body_.setOutlineThickness(1.0f);
    applyView();
}

// Helper function to set raw RGBA pixel values in the base texture pixel array
// and marks its row for upload to the GPU on the next draw()
void Renderer::setColor(int idx, std::uint8_t r, std::uint8_t g, std::uint8_t b) {
    pixels_[idx * 4 + 0] = r;
    pixels_[idx * 4 + 1] = g;
    pixels_[idx * 4 + 2] = b;

    // Grow the dirty row range to take in this cell's row
    const int y = idx / W_;
    if (dirtyY1_ <= dirtyY0_) { dirtyY0_ = y; dirtyY1_ = y + 1; }
    else { dirtyY0_ = std::min(dirtyY0_, y); dirtyY1_ = std::max(dirtyY1_, y + 1); }
}

// ----------------------------------------------------------------------------
// Cell Color Mapping
// ----------------------------------------------------------------------------
// Assigns pixel RGB colors according to current cell combustion state:
// - Unburned: Grayscale elevation shading (white = highest elevation); road cells tinted amber.
// - Burning: orange-red surface fire, orange torching, yellow active crown fire.
// - Burned: Dark red-brown char color.
void Renderer::paintBase(int idx, const std::vector<Cell>& grid) {
    switch (grid[idx].state) {
    case CellState::Unburned: {
        const std::uint8_t g = terrainShade_[idx];
        if (showRoads && grid[idx].roadClass != 0) {
            // Roads: amber, blended half-and-half with the elevation shade so the terrain still shows through
            setColor(idx, static_cast<std::uint8_t>((g + 230) / 2), static_cast<std::uint8_t>((g + 160) / 2),
                     static_cast<std::uint8_t>(g / 2));
        }
        else {
            setColor(idx, g, g, g);
        }
        break;
    }
    case CellState::Burning:
        // Colour by fire type so crown fire runs stand out (as FlamMap's crown fire activity map)
        if (grid[idx].fireType == 2)      setColor(idx, 255, 230, 60);   // Active crown fire: yellow
        else if (grid[idx].fireType == 1) setColor(idx, 255, 150, 0);    // Torching (passive): orange
        else                              setColor(idx, 255, 69, 0);     // Surface fire: orange-red
        break;
    case CellState::Burned:  setColor(idx, 110, 35, 25); break;  // Charcoal / Red-brown
    }
}

// Repaints the entire base grid texture array
void Renderer::paintAll(const std::vector<Cell>& grid) {
    for (int i = 0; i < W_ * H_; ++i) paintBase(i, grid);
}

// Repaints only dirty/modified grid cells for performance optimization
void Renderer::paintCells(const std::vector<Cell>& grid, const std::vector<int>& cells) {
    for (int idx : cells) paintBase(idx, grid);
}

// Sets or clears cyan containment perimeter ring highlights
void Renderer::setRing(const std::vector<int>& ring, const std::vector<Cell>& grid) {
    for (int idx : ringCells_) paintBase(idx, grid); // Restore previous ring cells to base terrain color
    ringCells_.clear();

    if (!showPerimeter) return;

    for (int idx : ring) setColor(idx, 0, 255, 255); // Highlight perimeter cells in Cyan
    ringCells_ = ring;
}

// ----------------------------------------------------------------------------
// Mission Visual Overlay Generator
// ----------------------------------------------------------------------------
// Renders:
// 1. Each sweep sector of the inner band, tinted in its drone's colour, with a stronger line on its borders.
// 2. Voronoi region borders in the outer zone (White) - the regions that give the ACO points of interest.
// 3. Standoff safety zone edge (Red).
// 4. Outer search zone limit (Yellow).
// 5. The sweep lanes, and closed flight paths for all drones.
// Also updates fleetStatus() (drone counts and any over-limit warning) for the window title.
void Renderer::setMissionVisuals(const MissionPlan& plan, const std::vector<Drone>& drones,
    const DistanceTransform& liveEdt) {
    // Reset only the part of the overlay the previous plan drew on (the rest is still transparent)
    for (int y = overlayDrawn_.y0; y < overlayDrawn_.y1; ++y) {
        std::fill(overlayPixels_.begin() + (static_cast<size_t>(y) * W_ + overlayDrawn_.x0) * 4,
                  overlayPixels_.begin() + (static_cast<size_t>(y) * W_ + overlayDrawn_.x1) * 4, 0);
    }
    // Every search-area cell (zone != 0) lies inside plan.bounds (mission_types.h), so that is all that needs scanning
    const GridRect box{ std::max(0, plan.bounds.x0), std::max(0, plan.bounds.y0),
                        std::min(W_, plan.bounds.x1), std::min(H_, plan.bounds.y1) };

    auto inGrid = [this](int x, int y) { return x >= 0 && x < W_ && y >= 0 && y < H_; };
    auto labelAt = [&](int x, int y) { return inGrid(x, y) ? plan.label[y * W_ + x] : -1; };
    auto zoneAt = [&](int x, int y) { return inGrid(x, y) ? plan.zone[y * W_ + x] : std::uint8_t(0); };
    auto ownerAt = [&](int x, int y) { return inGrid(x, y) && !plan.owner.empty() ? plan.owner[y * W_ + x] : -1; };
    auto holeAt = [&](int x, int y) { return inGrid(x, y) && liveEdt.squaredDistance(y * W_ + x) < NO_FLY_SQ; };
    // Drone id flying a sector (-1 if unknown)
    auto droneOf = [&](int sector) {
        return sector >= 0 && sector < static_cast<int>(plan.sectorDrone.size()) ? plan.sectorDrone[sector] : -1;
    };

    // Draw tints and lines along cell borders in overlay texture
    for (int y = box.y0; y < box.y1; ++y) {
        for (int x = box.x0; x < box.x1; ++x) {
            // The search area is every cell with a zone (inner band or outer zone). Only the outer zone has
            // Voronoi labels, so the zone, not the label, says whether a cell is in the search area.
            if (zoneAt(x, y) == 0) continue;
            const int l = labelAt(x, y);
            const int r = labelAt(x + 1, y), dn = labelAt(x, y + 1);

            sf::Uint8* px = &overlayPixels_[(y * W_ + x) * 4];

            if (zoneAt(x + 1, y) == 0 || zoneAt(x, y + 1) == 0 || zoneAt(x - 1, y) == 0 || zoneAt(x, y - 1) == 0) {
                // Boundary edge of active search zone
                if (holeAt(x + 1, y) || holeAt(x, y + 1) || holeAt(x - 1, y) || holeAt(x, y - 1)) {
                    // Standoff edge adjacent to fire (Red)
                    px[0] = 255; px[1] = 60; px[2] = 60; px[3] = 220;
                }
                else {
                    // Outer search limit (Yellow)
                    px[0] = 255; px[1] = 220; px[2] = 0; px[3] = 200;
                }
            }
            else if (zoneAt(x, y) == 1 && ownerAt(x, y) >= 0) {
                // Inner band: tint by the owning drone's colour; stronger on the border with another sector
                const int o = ownerAt(x, y);
                const bool border = (zoneAt(x + 1, y) == 1 && ownerAt(x + 1, y) != o)
                                 || (zoneAt(x, y + 1) == 1 && ownerAt(x, y + 1) != o);
                const sf::Color c = sectorColour(droneOf(o));
                px[0] = c.r; px[1] = c.g; px[2] = c.b; px[3] = border ? 200 : 55;
            }
            else if (zoneAt(x, y) == 2 && ((zoneAt(x + 1, y) == 2 && r != l) || (zoneAt(x, y + 1) == 2 && dn != l))) {
                // Voronoi region border in the outer zone (White)
                px[0] = 255; px[1] = 255; px[2] = 255; px[3] = 110;
            }
        }
    }
    // Upload the rows that changed: those of the old drawing (now cleared) and of the new one
    const GridRect rows = overlayDrawn_.unite(box);
    if (!rows.empty()) {
        overlayTex_.update(overlayPixels_.data() + static_cast<size_t>(rows.y0) * W_ * 4,
                           W_, rows.y1 - rows.y0, 0, rows.y0);
    }
    overlayDrawn_ = box;

    const float cs = static_cast<float>(CELL_SIZE);

    // Sweep lanes: thin white lines along each run (gap-fill lanes a little fainter)
    lanes_.clear();
    lanes_.setPrimitiveType(sf::Lines);
    for (const SweepLane& lane : plan.lanes) {
        const sf::Color c(255, 255, 255, lane.gapFill ? 60 : 90);
        for (size_t i = 0; i + 1 < lane.pts.size(); i += 2) {
            lanes_.append(sf::Vertex(sf::Vector2f(lane.pts[i].x * cs, lane.pts[i].y * cs), c));
            lanes_.append(sf::Vertex(sf::Vector2f(lane.pts[i + 1].x * cs, lane.pts[i + 1].y * cs), c));
        }
    }

    // Generate line-strip path polylines for each drone's route. Sweep routes take their sector's colour.
    // The fleet changes size, so this is rebuilt from the current drone list every plan.
    paths_.assign(drones.size(), sf::VertexArray(sf::LineStrip));
    for (size_t i = 0; i < drones.size(); ++i) {
        const Drone& d = drones[i];
        sf::Color c = d.isACO ? kAcoColour : sectorColour(d.id);
        c.a = 120; // Semi-transparent path line

        for (const Vec2& p : d.route) {
            paths_[i].append(sf::Vertex(sf::Vector2f(p.x * cs, p.y * cs), c));
        }

        // Loop path back to start point to close the circuit
        if (d.route.size() > 1) {
            paths_[i].append(sf::Vertex(sf::Vector2f(d.route.front().x * cs, d.route.front().y * cs), c));
        }
    }

    // Fleet status for the window title (main.cpp adds it): drone counts, the longest sweep lap and the ACO
    // revisit time, and a warning if the fleet is at its maximum and still can't keep within a limit
    int sweep = 0, aco = 0, returning = 0;
    for (const Drone& d : drones) {
        if (d.state == DroneState::Returning) ++returning;
        else if (d.isACO) ++aco;
        else ++sweep;
    }
    float longestLap = 0.0f;
    for (float lap : plan.sweepLapS) longestLap = std::max(longestLap, lap);
    char status[256];
    std::snprintf(status, sizeof(status), "  |  sweep drones %d (lap %.1f min)  ACO drones %d (revisit %.1f min)%s%s%s",
                  sweep, longestLap / 60.0f, aco, aco > 0 ? plan.acoLoopS / aco / 60.0f : 0.0f,
                  returning > 0 ? "  returning " : "", returning > 0 ? std::to_string(returning).c_str() : "",
                  plan.sweepOverLimit || plan.acoOverLimit ? "  |  WARNING: fleet at maximum, over the time limit" : "");
    fleetStatus_ = status;
}

// ----------------------------------------------------------------------------
// Render Frame Execution
// ----------------------------------------------------------------------------
// Displays base terrain, fire state updates, mission overlays, POIs, and dynamic 
// drone entities onto the SFML display window.
void Renderer::draw(const MissionPlan& plan, const std::vector<Drone>& drones) {
    // Send only the rows that changed since the last frame. Whole rows are contiguous in pixels_, so they go
    // up in one call without copying; most frames only a few rows round the fire front have changed.
    if (dirtyY1_ > dirtyY0_) {
        texture_.update(pixels_.data() + static_cast<size_t>(dirtyY0_) * W_ * 4,
                        W_, dirtyY1_ - dirtyY0_, 0, dirtyY0_);
        dirtyY0_ = dirtyY1_ = 0;
    }
    window_.clear(sf::Color::Black);
    window_.draw(sprite_);

    const float cs = static_cast<float>(CELL_SIZE);
    // World units per screen pixel: markers are scaled by this so they keep their on-screen size when zoomed
    const float perPixel = view_.width() / static_cast<float>(window_.getSize().x);

    // Cell grid lines, once cells are big enough on screen to tell apart (fading in as you zoom)
    const float cellPx = cs / perPixel;
    if (cellPx >= 8.0f) {
        const sf::Color lineColour(0, 0, 0, static_cast<sf::Uint8>(std::min(80.0f, 20.0f + (cellPx - 8.0f) * 4.0f)));
        const int x0 = std::max(0, static_cast<int>(view_.left() / cs));
        const int x1 = std::min(W_, static_cast<int>(std::ceil((view_.left() + view_.width()) / cs)));
        const int y0 = std::max(0, static_cast<int>(view_.top() / cs));
        const int y1 = std::min(H_, static_cast<int>(std::ceil((view_.top() + view_.height()) / cs)));
        sf::VertexArray lines(sf::Lines);
        for (int x = x0; x <= x1; ++x) {   // Vertical lines on cell edges
            lines.append(sf::Vertex(sf::Vector2f(x * cs, y0 * cs), lineColour));
            lines.append(sf::Vertex(sf::Vector2f(x * cs, y1 * cs), lineColour));
        }
        for (int y = y0; y <= y1; ++y) {   // Horizontal lines
            lines.append(sf::Vertex(sf::Vector2f(x0 * cs, y * cs), lineColour));
            lines.append(sf::Vertex(sf::Vector2f(x1 * cs, y * cs), lineColour));
        }
        window_.draw(lines);
    }
    marker_.setScale(perPixel, perPixel);
    body_.setScale(perPixel, perPixel);

    // Draw mission overlay details if enabled ('V' key toggle)
    if (showMission) {
        window_.draw(overlaySprite_);
        window_.draw(lanes_);
        for (const sf::VertexArray& path : paths_) window_.draw(path);

        // Draw the ACO points of interest (yellow), one in the outer zone of each Voronoi region
        for (const Region& rg : plan.regions) {
            if (rg.outerCount > 0) {
                marker_.setFillColor(sf::Color(255, 220, 0));
                marker_.setPosition(rg.poi.x * cs, rg.poi.y * cs);
                window_.draw(marker_);
            }
        }
    }

    // Terrain wind arrows ('W' key toggle), over the map and mission overlay, under the drones
    if (showWind) drawWindArrows(perPixel);

    // Render drone sensor coverage bubbles and physical drone body markers
    for (const Drone& d : drones) {
        const sf::Color c = d.state == DroneState::Returning ? kReturningColour
                          : d.isACO ? kAcoColour : sectorColour(d.id);

        // Render sensor radius circle outline, sized for this drone's payload: the sweep thermal swath (50 m) or
        // the ACO hazard-detection radius (300 m), sensorRadius() in drone.h. The origin is kept at the centre.
        const float r = sensorRadius(d) * CELL_SIZE;
        sensor_.setRadius(r);
        sensor_.setOrigin(r, r);
        sensor_.setOutlineColor(sf::Color(c.r, c.g, c.b, 160));
        sensor_.setPosition(d.pos.x * cs, d.pos.y * cs);
        window_.draw(sensor_);

        // Render drone body marker
        body_.setFillColor(c);
        body_.setPosition(d.pos.x * cs, d.pos.y * cs);
        window_.draw(body_);
    }

    window_.display();
}
// ============================================================================
// Terrain wind arrows
// ============================================================================

// Keeps a pointer to the wind field and works out its speed range once (the longest arrow is the fastest wind)
void Renderer::setWindField(const WindField* field, float openKmh) {
    wind_ = field && !field->speedKmh.empty() ? field : nullptr;
    windOpenKmh_ = openKmh;
    windMinKmh_ = windMaxKmh_ = 0.0f;
    if (wind_) {
        const auto range = std::minmax_element(wind_->speedKmh.begin(), wind_->speedKmh.end());
        windMinKmh_ = *range.first;
        windMaxKmh_ = *range.second;
    }
}

// ----------------------------------------------------------------------------
// Draws the arrows buildWindArrows picks for the current view. Each arrow is a shaft and two head strokes,
// drawn as thin rectangles so they can be thicker than SFML's 1-pixel lines: first WIND_OUTLINE_PX wide in
// translucent black (an outline, so pale arrows still show on the light terrain shading and on the mission
// overlay), then WIND_STROKE_PX wide in the arrow's colour. Widths are in screen pixels, converted with
// perPixel, so arrows look the same at every zoom. Rebuilt every frame: a few hundred arrows at most, since
// their spacing on screen stays about WIND_ARROW_SPACING_PX whatever the zoom.
// ----------------------------------------------------------------------------
void Renderer::drawWindArrows(float perPixel) {
    if (!wind_) return;
    constexpr float WIND_STROKE_PX = 1.6f;    // Coloured stroke width, screen pixels
    constexpr float WIND_OUTLINE_PX = 3.6f;   // Dark outline width (1 px each side of the stroke)
    const std::vector<WindArrow> arrows = buildWindArrows(*wind_, view_, perPixel, windOpenKmh_, windMaxKmh_);
    sf::VertexArray outline(sf::Quads), strokes(sf::Quads);

    // Appends segment (ax, ay) -> (bx, by) as a rectangle `width` world units wide, extended by half a width
    // at both ends so the three strokes of an arrow join cleanly at the tip
    const auto addSegment = [](sf::VertexArray& va, float ax, float ay, float bx, float by, float width, sf::Color c) {
        float dx = bx - ax, dy = by - ay;
        const float len = std::sqrt(dx * dx + dy * dy);
        if (len <= 0.0f) return;
        dx /= len;
        dy /= len;
        const float h = 0.5f * width;
        const float nx = -dy * h, ny = dx * h;          // Half-width across the segment
        ax -= dx * h; ay -= dy * h;                      // Extend both ends
        bx += dx * h; by += dy * h;
        va.append(sf::Vertex(sf::Vector2f(ax + nx, ay + ny), c));
        va.append(sf::Vertex(sf::Vector2f(bx + nx, by + ny), c));
        va.append(sf::Vertex(sf::Vector2f(bx - nx, by - ny), c));
        va.append(sf::Vertex(sf::Vector2f(ax - nx, ay - ny), c));
    };
    // The three strokes of arrow a (shaft and the two head strokes, all ending at the tip)
    const auto addArrow = [&](sf::VertexArray& va, const WindArrow& a, float width, sf::Color c) {
        addSegment(va, a.x0, a.y0, a.x1, a.y1, width, c);
        addSegment(va, a.hx0, a.hy0, a.x1, a.y1, width, c);
        addSegment(va, a.hx1, a.hy1, a.x1, a.y1, width, c);
    };
    const sf::Color shade(0, 0, 0, 170);
    for (const WindArrow& a : arrows) {
        addArrow(outline, a, WIND_OUTLINE_PX * perPixel, shade);
        addArrow(strokes, a, WIND_STROKE_PX * perPixel, sf::Color(a.r, a.g, a.b));
    }
    window_.draw(outline);
    window_.draw(strokes);
}

// ============================================================================
// Zoom and Pan
// ============================================================================

// Copies the viewport into the window. Everything drawn afterwards (grid, overlays, drones) uses it, and
// mapPixelToCoords (mouse clicks) follows it too.
void Renderer::applyView() {
    sf::View v(sf::FloatRect(view_.left(), view_.top(), view_.width(), view_.height()));
    window_.setView(v);
}

// ----------------------------------------------------------------------------
// Mouse and keyboard controls for the view
// ----------------------------------------------------------------------------
bool Renderer::handleViewEvent(const sf::Event& event) {
    const float perPixel = view_.width() / static_cast<float>(window_.getSize().x);

    switch (event.type) {
    case sf::Event::MouseWheelScrolled: {
        // Zoom about the point under the cursor: one notch = VIEW_ZOOM_STEP
        if (event.mouseWheelScroll.wheel != sf::Mouse::VerticalWheel) return false;
        const sf::Vector2f at = window_.mapPixelToCoords(sf::Vector2i(event.mouseWheelScroll.x, event.mouseWheelScroll.y));
        view_.zoomAt(at.x, at.y, std::pow(VIEW_ZOOM_STEP, event.mouseWheelScroll.delta));
        applyView();
        return true;
    }
    case sf::Event::MouseButtonPressed:
        // Right or middle button starts a drag (left button is left free for igniting cells)
        if (event.mouseButton.button != sf::Mouse::Right && event.mouseButton.button != sf::Mouse::Middle) return false;
        dragging_ = true;
        lastMouse_ = sf::Vector2i(event.mouseButton.x, event.mouseButton.y);
        return true;
    case sf::Event::MouseButtonReleased:
        if (event.mouseButton.button != sf::Mouse::Right && event.mouseButton.button != sf::Mouse::Middle) return false;
        dragging_ = false;
        return true;
    case sf::Event::MouseMoved: {
        if (!dragging_) return false;
        // The map follows the mouse: move the view the opposite way to the cursor
        const sf::Vector2i now(event.mouseMove.x, event.mouseMove.y);
        view_.pan((lastMouse_.x - now.x) * perPixel, (lastMouse_.y - now.y) * perPixel);
        lastMouse_ = now;
        applyView();
        return true;
    }
    case sf::Event::KeyPressed: {
        const float step = 0.1f * view_.width();   // Arrow keys move a tenth of the visible width
        switch (event.key.code) {
        case sf::Keyboard::Add: case sf::Keyboard::Equal:
            view_.zoomAt(view_.centreX(), view_.centreY(), VIEW_ZOOM_STEP); break;
        case sf::Keyboard::Subtract: case sf::Keyboard::Hyphen:
            view_.zoomAt(view_.centreX(), view_.centreY(), 1.0f / VIEW_ZOOM_STEP); break;
        case sf::Keyboard::Left:  view_.pan(-step, 0); break;
        case sf::Keyboard::Right: view_.pan(step, 0); break;
        case sf::Keyboard::Up:    view_.pan(0, -step); break;
        case sf::Keyboard::Down:  view_.pan(0, step); break;
        case sf::Keyboard::Num0: case sf::Keyboard::Numpad0: case sf::Keyboard::Home:
            view_.reset(); break;
        default:
            return false;
        }
        applyView();
        return true;
    }
    default:
        return false;
    }
}

// ----------------------------------------------------------------------------
// Frame the fire: fit the bounding box of the mask, with 300 m of margin (30 cells of 10 m)
// ----------------------------------------------------------------------------
void Renderer::frameMask(const std::vector<std::uint8_t>& mask) {
    int x0, y0, x1, y1;
    if (!maskBounds(mask, W_, H_, x0, y0, x1, y1)) return;   // No fire yet
    const float cs = static_cast<float>(CELL_SIZE);
    view_.frame(x0 * cs, y0 * cs, (x1 + 1) * cs, (y1 + 1) * cs, cellsFromMetres(300.0f) * cs);
    applyView();
}
