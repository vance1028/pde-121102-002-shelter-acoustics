// Trace-level analysis and scenario CSV parsing for the sound field review.
#ifndef ANALYSIS_HPP
#define ANALYSIS_HPP

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace fieldtool {

struct TraceStats {
    bool heard = false;          // threshold reached inside the window
    double arrival = -1.0;       // first time |p| crosses threshold
    double peakAbs = 0.0;        // max |p| inside the window
    double pMin = 0.0;           // signed pressure extrema in the window
    double pMax = 0.0;
    double firstEchoGap = -1.0;  // arrival -> next local |p| maximum
    double minPeakGap = -1.0;    // smallest gap between consecutive peaks
    double medianPeakGap = -1.0;
    std::vector<double> peakTimes;
};

// Stats over a probe history restricted to [t0, t1]. A peak is a local
// maximum of |p|; the arrival is the first threshold crossing.
inline TraceStats analyzeTrace(const std::vector<double>& h, double dt,
                               double t0, double t1, double threshold) {
    TraceStats st;
    if (h.empty()) return st;
    int i0 = std::max(1, static_cast<int>(std::ceil(t0 / dt)));
    int i1 = std::min(static_cast<int>(h.size()) - 1,
                      static_cast<int>(std::floor(t1 / dt)));
    if (i1 < i0) return st;

    st.pMin = st.pMax = h[i0];
    for (int i = i0; i <= i1; ++i) {
        st.pMin = std::min(st.pMin, h[i]);
        st.pMax = std::max(st.pMax, h[i]);
        if (std::abs(h[i]) > st.peakAbs) st.peakAbs = std::abs(h[i]);
    }

    for (int i = i0; i <= i1; ++i) {
        if (std::abs(h[i]) >= threshold) {
            st.heard = true;
            st.arrival = i * dt;
            break;
        }
    }
    if (!st.heard) return st;

    // Distinct arrivals: local maxima of |p| at or above the threshold.
    // Two maxima count as separate wave packets only if the signal drops
    // back under the threshold between them, so sample-level plateaus on a
    // single hump never produce a spurious zero-length "echo".
    std::vector<double> peaks;
    for (int i = std::max(1, i0); i < i1; ++i) {
        const double a = std::abs(h[i - 1]);
        const double b = std::abs(h[i]);
        const double c = std::abs(h[i + 1]);
        if (!(b >= a && b >= c && b >= threshold)) continue;
        if (peaks.empty()) {
            peaks.push_back(i * dt);
            continue;
        }
        const int last = static_cast<int>(std::lround(peaks.back() / dt));
        double trough = b;
        for (int k = last + 1; k < i; ++k)
            trough = std::min(trough, std::abs(h[k]));
        if (trough < threshold) peaks.push_back(i * dt);
    }
    st.peakTimes = peaks;

    // The first distinct peak is the arrival packet. An echo exists only
    // when a second separated packet is present; a single hump has no
    // measurable reflection gap even though its maximum trails the
    // threshold crossing by a few samples.
    if (peaks.size() >= 2)
        st.firstEchoGap = peaks[1] - st.arrival;

    if (peaks.size() >= 2) {
        std::vector<double> gaps;
        gaps.reserve(peaks.size() - 1);
        for (std::size_t k = 1; k < peaks.size(); ++k)
            gaps.push_back(peaks[k] - peaks[k - 1]);
        std::sort(gaps.begin(), gaps.end());
        st.minPeakGap = gaps.front();
        st.medianPeakGap = gaps[gaps.size() / 2];
    }
    return st;
}

// A zone is confirmed at a quartile sample when the announcement window
// reaches the threshold and either no separated late reflection is present
// or the first distinct echo follows the threshold crossing within 0.20
// (protocol requirement). A later echo beyond 0.20 makes the point fail.
inline bool confirmable(const TraceStats& st) {
    if (!st.heard) return false;
    if (st.peakTimes.size() < 2) return true;
    return st.firstEchoGap < 0.20;
}

struct Box {
    double x0, x1, y0, y1;
};

struct MicSpec {
    std::string kind;  // mic | mic_clipped
    double x, y, t0, t1, value, lo, hi;
};

struct TrialSpec {
    double x, y, t0, t1, threshold, lo, hi;
};

struct Scenario {
    std::string name;
    Box source{};
    double sourceAmp = 0.0, sourceTau = 0.12;
    Box curtain{};
    double etaLo = 0.0, etaHi = 0.0, etaNominal = 0.0;
    std::vector<MicSpec> mics;
    bool hasTrial = false;
    TrialSpec trial{};
    std::vector<Box> zones;
};

inline std::vector<std::string> csvFields(const std::string& line) {
    std::vector<std::string> r;
    std::stringstream ss(line);
    std::string v;
    while (std::getline(ss, v, ',')) r.push_back(v);
    return r;
}

// Reads one scenario ("normal" or "boundary") from the benchmark CSV.
inline Scenario loadScenario(const std::string& path, const std::string& want) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open " + path);
    std::string line;
    if (!std::getline(in, line))
        throw std::runtime_error("empty scenario file");
    const auto header = csvFields(line);
    auto col = [&](const std::string& key) {
        auto it = std::find(header.begin(), header.end(), key);
        if (it == header.end())
            throw std::runtime_error("missing column " + key);
        return static_cast<std::size_t>(it - header.begin());
    };
    const auto cKind = col("kind"), cX0 = col("x0"), cX1 = col("x1"),
               cY0 = col("y0"), cY1 = col("y1"), cT0 = col("t0"),
               cT1 = col("t1"), cValue = col("value"), cLo = col("lo"),
               cHi = col("hi");

    Scenario sc;
    sc.name = want;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        const auto r = csvFields(line);
        if (r.size() != header.size())
            throw std::runtime_error("malformed scenario row");
        if (r[0] != want) continue;
        const auto f = [&](std::size_t k) { return std::stod(r[k]); };
        const std::string kind = r[cKind];
        if (kind == "source") {
            sc.source = {f(cX0), f(cX1), f(cY0), f(cY1)};
            sc.sourceAmp = f(cValue);
            sc.sourceTau = f(cT1);
        } else if (kind == "curtain") {
            sc.curtain = {f(cX0), f(cX1), f(cY0), f(cY1)};
            sc.etaNominal = f(cValue);
            sc.etaLo = f(cLo);
            sc.etaHi = f(cHi);
        } else if (kind == "mic" || kind == "mic_clipped") {
            sc.mics.push_back(
                {kind, f(cX0), f(cY0), f(cT0), f(cT1), f(cValue), f(cLo),
                 f(cHi)});
        } else if (kind == "trial") {
            sc.hasTrial = true;
            sc.trial = {f(cX0), f(cY0), f(cT0), f(cT1), f(cValue), f(cLo),
                        f(cHi)};
        } else if (kind == "zone") {
            sc.zones.push_back({f(cX0), f(cX1), f(cY0), f(cY1)});
        }
    }
    if (!sc.source.x1 || sc.zones.empty())
        throw std::runtime_error("scenario " + want + " incomplete");
    return sc;
}

// Nine interior quartile sample points of a rest zone (3 x 3), each
// standing for one quartile sub-region.
inline std::vector<std::pair<double, double>> quartilePoints(const Box& b) {
    std::vector<std::pair<double, double>> pts;
    for (int jy = 0; jy < 3; ++jy)
        for (int ix = 0; ix < 3; ++ix)
            pts.emplace_back(b.x0 + (ix + 0.5) * (b.x1 - b.x0) / 3.0,
                             b.y0 + (jy + 0.5) * (b.y1 - b.y0) / 3.0);
    return pts;
}

}  // namespace fieldtool
#endif
