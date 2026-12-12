// 2-D pressure-wave FDTD core.
//
// Solves, on the unit square with a uniform rectangular grid,
//   p_tt + eta(x,y) p_t = div(c^2 grad p) + s(x,y,t)
// with one of:
//   - impedance walls  d_n p = -z p_t            (field cases)
//   - rigid walls      d_n p = 0
//   - Dirichlet p = 0 on all four sides          (analytic reference)
// eta > 0 is supported inside a rectangular "curtain" strip; pressure and
// flux stay continuous because damping is a node-local term.
//
// Time integration is an explicit leapfrog with the damping term centred:
//   (pnew - 2p + pold)/dt^2 + eta (pnew - pold)/(2 dt) = L p + s
// Impedance boundaries are realised with a first-order ghost node
//   p_ghost = g*(p_in + 2 q (p - pold)), q = dt z / dn, g = 1/(1+q)
// which keeps the same leapfrog stencil at wall nodes (corners included).
#ifndef WAVE_HPP
#define WAVE_HPP

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace wave {

struct Probe {
    double x = 0.0;
    double y = 0.0;
    std::vector<double> history;  // length nsteps + 1, sampled at t = n*dt
};

struct Config {
    int nx = 192;          // number of cells in x (nodes nx+1)
    int ny = 128;          // number of cells in y (nodes ny+1)
    int nsteps = 400;      // steps of size dt, final time nsteps*dt = 2.0
    double dt = 0.005;
    double c = 0.8;

    // Wall impedance z in d_n p = -z p_t for left/right/top/bottom.
    double zLeft = 0.12, zRight = 0.18, zTop = 0.08, zBottom = 0.08;
    enum BoundaryMode { IMPEDANCE = 0, RIGID = 1, DIRICHLET = 2 };
    int bmode = IMPEDANCE;

    // Curtain strip with constant damping eta.
    bool hasCurtain = false;
    double cx0 = 0, cx1 = 0, cy0 = 0, cy1 = 0, eta = 0.0;

    // Half-sine volume source s = amp * sin(pi t/tau) * 1_rect / weight.
    bool hasSource = false;
    double sx0 = 0, sx1 = 0, sy0 = 0, sy1 = 0, sAmp = 0.0, sTau = 0.12;

    // Analytic single-mode initial state for the uniform reference:
    // p(x,y,0) = amp sin(pi x) sin(pi y), initial velocity zero.
    bool analyticInit = false;
    double aAmp = 0.0, dWave = 0.0;
};

struct EnergyCheck {
    double t = 0.0;
    double total = 0.0;       // kinetic + gradient energy
    double kinetic = 0.0;
    double gradient = 0.0;
    double dissipated = 0.0;  // cumulative energy removed by eta
};

struct Sink {
    std::string fieldPath;                  // streamed float32 frames, "" disables
    std::vector<double> energyTimes;        // times at which energy is reported
};

struct Result {
    double runtimeSeconds = 0.0;
    double cflNumber = 0.0;
    double maxAbsPressure = 0.0;
    std::vector<EnergyCheck> energies;
    std::size_t nodeCount = 0;
};

namespace detail {

inline std::size_t idx(int i, int j, int nx) {
    return static_cast<std::size_t>(j) * static_cast<std::size_t>(nx + 1) +
           static_cast<std::size_t>(i);
}

inline double steadySeconds() {
    using clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(clock::now().time_since_epoch())
        .count();
}

}  // namespace detail

// Runs one simulation; probes are resized and filled with nsteps+1 samples.
inline Result runSimulation(const Config& cfg, std::vector<Probe>& probes,
                            const Sink& sink) {
    using namespace detail;
    Result out;
    const double t0 = steadySeconds();

    const int nx = cfg.nx, ny = cfg.ny;
    const std::size_t n = static_cast<std::size_t>(nx + 1) *
                          static_cast<std::size_t>(ny + 1);
    out.nodeCount = n;
    const double dx = 1.0 / nx, dy = 1.0 / ny, dt = cfg.dt;
    const double c2 = cfg.c * cfg.c;
    const double rxs = c2 * dt * dt / (dx * dx);
    const double rys = c2 * dt * dt / (dy * dy);
    out.cflNumber =
        cfg.c * dt * std::sqrt(1.0 / (dx * dx) + 1.0 / (dy * dy));

    std::vector<double> pold(n, 0.0), p(n, 0.0), pnew(n, 0.0), etaNode(n, 0.0);
    std::vector<float> frame;

    // Node-local damping mask for the curtain strip.
    if (cfg.hasCurtain && cfg.eta > 0.0) {
        for (int j = 0; j <= ny; ++j) {
            const double y = j * dy;
            for (int i = 0; i <= nx; ++i) {
                const double x = i * dx;
                if (x >= cfg.cx0 && x <= cfg.cx1 && y >= cfg.cy0 &&
                    y <= cfg.cy1)
                    etaNode[idx(i, j, nx)] = cfg.eta;
            }
        }
    }

    // Source weights (node membership of the source rectangle). The forcing
    // s is a per-area density. On the discrete grid its contribution at each
    // node is s * nodeArea, and the pulse is normalised so its spatial mean
    // equals the prescribed amplitude, i.e. sum(weights) = source area.
    std::vector<unsigned char> srcMask;
    double srcWeight = 0.0;
    const double nodeArea = dx * dy;
    if (cfg.hasSource) {
        srcMask.assign(n, 0);
        for (int j = 0; j <= ny; ++j) {
            const double y = j * dy;
            for (int i = 0; i <= nx; ++i) {
                const double x = i * dx;
                if (x >= cfg.sx0 && x <= cfg.sx1 && y >= cfg.sy0 &&
                    y <= cfg.sy1) {
                    srcMask[idx(i, j, nx)] = 1;
                    srcWeight += nodeArea;
                }
            }
        }
        if (srcWeight <= 0.0) throw std::runtime_error("empty source region");
    }

    // Analytic single-mode initial condition (zero initial velocity).
    if (cfg.analyticInit) {
        const double pi = std::acos(-1.0);
        for (int j = 0; j <= ny; ++j) {
            const double y = j * dy;
            for (int i = 0; i <= nx; ++i) {
                const double x = i * dx;
                const double v =
                    cfg.aAmp * std::sin(pi * x) * std::sin(pi * y);
                p[idx(i, j, nx)] = v;
                pold[idx(i, j, nx)] = v;
            }
        }
    }

    // Precompute bilinear probe interpolation anchors.
    struct Anchor {
        int i0, j0;
        double fx, fy;
    };
    std::vector<Anchor> anchors(probes.size());
    for (std::size_t k = 0; k < probes.size(); ++k) {
        const double gx = probes[k].x / dx;
        const double gy = probes[k].y / dy;
        int i0 = static_cast<int>(std::floor(gx));
        int j0 = static_cast<int>(std::floor(gy));
        i0 = std::clamp(i0, 0, nx - 1);
        j0 = std::clamp(j0, 0, ny - 1);
        anchors[k] = {i0, j0, gx - i0, gy - j0};
        probes[k].history.assign(cfg.nsteps + 1, 0.0);
    }
    auto sample = [&](const std::vector<double>& f, const Anchor& a) {
        const double v00 = f[idx(a.i0, a.j0, nx)];
        const double v10 = f[idx(a.i0 + 1, a.j0, nx)];
        const double v01 = f[idx(a.i0, a.j0 + 1, nx)];
        const double v11 = f[idx(a.i0 + 1, a.j0 + 1, nx)];
        return (1 - a.fx) * (1 - a.fy) * v00 + a.fx * (1 - a.fy) * v10 +
               (1 - a.fx) * a.fy * v01 + a.fx * a.fy * v11;
    };
    for (std::size_t k = 0; k < probes.size(); ++k)
        probes[k].history[0] = sample(p, anchors[k]);

    // Energy checkpoint schedule (nearest step to each requested time).
    std::vector<int> energySteps;
    energySteps.reserve(sink.energyTimes.size());
    for (double tt : sink.energyTimes)
        energySteps.push_back(std::clamp(
            static_cast<int>(std::lround(tt / dt)), 0, cfg.nsteps));

    std::ofstream field;
    if (!sink.fieldPath.empty()) {
        field.open(sink.fieldPath, std::ios::binary | std::ios::trunc);
        if (!field) throw std::runtime_error("cannot open field output");
        const char magic[8] = {'W', 'A', 'V', 'E', 'F', 'L', 'D', '1'};
        field.write(magic, 8);
        const int32_t hdr[3] = {nx, ny, cfg.nsteps};
        field.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
        const double hdrD[4] = {dt, dx, dy, cfg.c};
        field.write(reinterpret_cast<const char*>(hdrD), sizeof(hdrD));
        frame.resize(n);
    }

    const double area = dx * dy;
    double dissipated = 0.0;
    double maxAbs = 0.0;

    auto recordEnergy = [&](int step) {
        double kin = 0.0, grad = 0.0;
        for (int j = 0; j <= ny; ++j) {
            for (int i = 0; i <= nx; ++i) {
                const double pc = p[idx(i, j, nx)];
                const double po = pold[idx(i, j, nx)];
                const double pn = pnew[idx(i, j, nx)];
                // Centred velocity; at step 0 the prescribed initial
                // velocity is zero (analytic reference and field alike).
                const double vel =
                    step == 0 ? 0.0 : (pn - po) / (2.0 * dt);
                kin += area * vel * vel;
                double gx = 0.0, gy = 0.0;
                if (cfg.bmode == Config::DIRICHLET) {
                    // One-sided differences, ghost value fixed at zero.
                    gx = (i == nx) ? (0.0 - pc) / dx
                                  : (p[idx(i + 1, j, nx)] - pc) / dx;
                    if (i == 0) gx = (p[idx(1, j, nx)] - 0.0) / dx;
                    gy = (j == ny) ? (0.0 - pc) / dy
                                  : (p[idx(i, j + 1, nx)] - pc) / dy;
                    if (j == 0) gy = (p[idx(i, 1, nx)] - 0.0) / dy;
                } else {
                    gx = (i == nx) ? (pc - p[idx(i - 1, j, nx)]) / dx
                                  : (p[idx(i + 1, j, nx)] - pc) / dx;
                    gy = (j == ny) ? (pc - p[idx(i, j - 1, nx)]) / dy
                                  : (p[idx(i, j + 1, nx)] - pc) / dy;
                }
                grad += area * c2 * (gx * gx + gy * gy);
            }
        }
        EnergyCheck e;
        e.t = step * dt;
        e.kinetic = 0.5 * kin;
        e.gradient = 0.5 * grad;
        e.total = e.kinetic + e.gradient;
        e.dissipated = dissipated;
        out.energies.push_back(e);
    };

    const double qxL = dt * cfg.zLeft / dx, qxR = dt * cfg.zRight / dx;
    const double qyB = dt * cfg.zBottom / dy, qyT = dt * cfg.zTop / dy;
    const double gxL = 1.0 / (1.0 + qxL), gxR = 1.0 / (1.0 + qxR);
    const double gyB = 1.0 / (1.0 + qyB), gyT = 1.0 / (1.0 + qyT);
    constexpr double PI = 3.14159265358979323846;

    // Record any checkpoints that fall on the initial state (step 0).
    while (!energySteps.empty() && energySteps.front() == 0) {
        recordEnergy(0);
        energySteps.erase(energySteps.begin());
    }

    for (int step = 1; step <= cfg.nsteps; ++step) {
        const double t = step * dt;
        const bool firstStep = (step == 1);
        double srcNow = 0.0;
        if (cfg.hasSource && t <= cfg.sTau + 1e-12)
            srcNow = cfg.sAmp * std::sin(PI * t / cfg.sTau) / srcWeight;
        // At the first step the initial velocity is zero, so the impedance
        // condition d_n p = -z p_t reduces to a zero-gradient ghost.
        const int stepBMode =
            (firstStep && cfg.bmode == Config::IMPEDANCE)
                ? Config::RIGID
                : cfg.bmode;

        for (int j = 0; j <= ny; ++j) {
            for (int i = 0; i <= nx; ++i) {
                const std::size_t k = idx(i, j, nx);
                if (cfg.bmode == Config::DIRICHLET &&
                    (i == 0 || j == 0 || i == nx || j == ny)) {
                    pnew[k] = 0.0;
                    continue;
                }

                double ax = 0.0, ay = 0.0;
                const double pc = p[k];
                const double po = pold[k];

                // x second derivative with the selected wall treatment.
                if (i == 0) {
                    if (stepBMode == Config::RIGID) {
                        ax = rxs * (p[idx(1, j, nx)] - pc);
                    } else {
                        const double pr = p[idx(1, j, nx)];
                        ax = rxs *
                             (gxL * (pr + 2.0 * qxL * (pc - po)) - 2.0 * pc);
                    }
                } else if (i == nx) {
                    if (stepBMode == Config::RIGID) {
                        ax = rxs * (p[idx(nx - 1, j, nx)] - pc);
                    } else {
                        const double pl = p[idx(nx - 1, j, nx)];
                        ax = rxs *
                             (gxR * (pl + 2.0 * qxR * (pc - po)) - 2.0 * pc);
                    }
                } else {
                    ax = rxs * (p[idx(i + 1, j, nx)] +
                                p[idx(i - 1, j, nx)] - 2.0 * pc);
                }

                if (j == 0) {
                    if (stepBMode == Config::RIGID) {
                        ay = rys * (p[idx(i, 1, nx)] - pc);
                    } else {
                        const double pt = p[idx(i, 1, nx)];
                        ay = rys *
                             (gyB * (pt + 2.0 * qyB * (pc - po)) - 2.0 * pc);
                    }
                } else if (j == ny) {
                    if (stepBMode == Config::RIGID) {
                        ay = rys * (p[idx(i, ny - 1, nx)] - pc);
                    } else {
                        const double pb = p[idx(i, ny - 1, nx)];
                        ay = rys *
                             (gyT * (pb + 2.0 * qyT * (pc - po)) - 2.0 * pc);
                    }
                } else {
                    ay = rys * (p[idx(i, j + 1, nx)] +
                                p[idx(i, j - 1, nx)] - 2.0 * pc);
                }

                const double s =
                    (cfg.hasSource && srcMask[k]) ? dt * dt * srcNow : 0.0;
                const double eta = etaNode[k];
                double v;
                if (firstStep) {
                    // Taylor start with zero initial velocity: p(dt) = p +
                    // 0.5 dt^2 (L p + s); damping term starts at order dt^3.
                    v = pc + 0.5 * (ax + ay + s);
                } else {
                    const double alpha = 1.0 / (1.0 + 0.5 * dt * eta);
                    v = alpha * (2.0 * pc - po + ax + ay + s +
                                 0.5 * dt * eta * po);
                }
                pnew[k] = v;
                if (std::abs(v) > maxAbs) maxAbs = std::abs(v);
                if (eta > 0.0) {
                    // Energy removed by the damping strip: eta * p_t^2
                    // integrated over the node area and time step.
                    const double velD = (v - po) / (2.0 * dt);
                    dissipated += area * eta * velD * velD * dt;
                }
            }
        }

        for (std::size_t k = 0; k < probes.size(); ++k)
            probes[k].history[step] = sample(pnew, anchors[k]);

        if (field.is_open()) {
            for (std::size_t k = 0; k < n; ++k)
                frame[k] = static_cast<float>(pnew[k]);
            field.write(reinterpret_cast<const char*>(frame.data()),
                        static_cast<std::streamsize>(n * sizeof(float)));
        }

        if (!energySteps.empty()) {
            const int want = energySteps.front();
            if (step == want) {
                recordEnergy(step);
                energySteps.erase(energySteps.begin());
            }
        }

        pold.swap(p);
        p.swap(pnew);
    }

    out.maxAbsPressure = maxAbs;
    out.runtimeSeconds = steadySeconds() - t0;
    return out;
}

// Analytic reference pressure: a sin(pi x) sin(pi y) cos(sqrt(2) pi d t),
// wave speed d on the unit square with Dirichlet walls.
inline double analyticReference(double a, double d, double t, double x,
                                double y) {
    const double pi = std::acos(-1.0);
    return a * std::sin(pi * x) * std::sin(pi * y) *
           std::cos(std::sqrt(2.0) * pi * d * t);
}

}  // namespace wave
#endif
