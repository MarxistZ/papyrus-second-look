// Optional benchmark only. The interpolation kernel and derivatives come
// directly from five separately fetched, pinned ScrollPrize/villa headers.
#include "grid/derivatives.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Index = std::array<int, 3>;
using Block = std::array<uint32_t, 32 * 32>;

int argument(const char* in) {
    size_t end = 0;
    const int n = std::stoi(in, &end);
    if (in[end] || n < 0 || n > 10000000) throw std::runtime_error("invalid integer");
    return n;
}
} // namespace

int main(int argc, char** argv) try {
    static_assert(sizeof(float) == 4 && sizeof(int) == 4);
    if (argc != 11) throw std::runtime_error("use compare_ct.py");
    Index shape{argument(argv[1]), argument(argv[2]), argument(argv[3])};
    const int x0 = argument(argv[4]), y0 = argument(argv[5]);
    const int x1 = argument(argv[6]), y1 = argument(argv[7]);
    const int nu = argument(argv[8]), nv = argument(argv[9]);
    int wh[2];
    if (!std::cin.read(reinterpret_cast<char*>(wh), sizeof(wh))) throw std::runtime_error("no shape");
    const int w = wh[0], h = wh[1];
    if (w < 2 || h < 2 || int64_t(w) * h > 10000000 || x0 >= x1 || y0 >= y1 ||
        x1 >= w || y1 >= h || nu < 1 || nv < 1 || nu > 4096 || nv > 4096 ||
        int64_t(x1 - x0) * (y1 - y0) * nu * nv > 500000000)
        throw std::runtime_error("invalid or oversized benchmark");
    const int n = w * h;
    std::vector<float> plane(n), xyz(3*n), du(3*n), dv(3*n), duv(3*n);
    auto valid = std::make_unique<bool[]>(n);
    std::fill_n(valid.get(), n, true);
    for (int a = 0; a < 3; ++a) {
        if (!std::cin.read(reinterpret_cast<char*>(plane.data()), n*sizeof(float)))
            throw std::runtime_error("short input");
        for (int k = 0; k < n; ++k) {
            xyz[3*k+a] = plane[k];
            valid[k] = valid[k] && std::isfinite(plane[k]) && plane[k] >= 0;
        }
    }
    vcr::grid::PointMap mapping;
    mapping.width = w;
    mapping.height = h;
    vcr::grid::GridView view;
    view.xyz = xyz.data();
    view.valid = valid.get();
    view.du = du.data();
    view.dv = dv.data();
    view.duv = duv.data();
    const vcr::grid::Derivatives derivatives{view, h, w};
    for (int k = 0; k < n; ++k) derivatives.firstAt(k, du.data(), dv.data());
    for (int k = 0; k < n; ++k) derivatives.mixedAt(k, duv.data());

    std::map<Index, Block> blocks;
    Index last{-1, -1, -1};
    Block* cached = nullptr;
    const int64_t stop_u = int64_t(x1)*nu + (x1 == w-1);
    const int64_t stop_v = int64_t(y1)*nv + (y1 == h-1);
    int64_t samples = 0;
    // Keep the query grid anchored to the uncut surface. Use double only
    // for the bounds test, as in the NumPy mixed-dtype comparison.
    for (int64_t j = int64_t(y0)*nv; j < stop_v; ++j) {
        const float y = float(j) / nv;
        for (int64_t i = int64_t(x0)*nu; i < stop_u; ++i) {
            float p[3];
            if (!vcr::grid::point(mapping, view, float(i)/nu, y, p)) continue;
            ++samples;
            Index q;
            bool inside = true;
            for (int a = 0; a < 3; ++a) {
                if (!(p[a] >= 0 && double(p[a]) < shape[a] - 0.5)) {
                    inside = false;
                    break;
                }
                q[a] = int(std::floor(p[a] + 0.5f));
            }
            if (!inside) continue;
            Index b{q[0]/32, q[1]/32, q[2]/32};
            if (b != last) {
                cached = &blocks[b];
                if (blocks.size() > 65536) throw std::runtime_error("reference too large");
                last = b;
            }
            (*cached)[(q[2]%32)*32 + q[1]%32] |= uint32_t(1) << (q[0]%32);
        }
    }
    std::ofstream file(argv[10], std::ios::binary);
    for (const auto& [b, mask] : blocks) {
        file.write(reinterpret_cast<const char*>(b.data()), 12);
        file.write(reinterpret_cast<const char*>(mask.data()), sizeof(mask));
    }
    file.close();
    if (!file) throw std::runtime_error("write failed");
    std::cout << samples << '\n';
    return 0;
} catch (const std::exception& exc) {
    std::cerr << "probe: " << exc.what() << '\n';
    return 1;
}
