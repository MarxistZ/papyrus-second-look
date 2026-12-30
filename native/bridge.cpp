// Binary adapter for the upstream one-argument call. No reference, scale,
// neighbors, case ID, target normals or CT are passed to this program.
#include "vc/core/util/InpaintSurface.hpp"
#include <opencv2/core.hpp>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>

int main()
{
    static_assert(sizeof(float) == 4 && std::numeric_limits<float>::is_iec559);
    static_assert(sizeof(cv::Vec3f) == 12);
    const std::uint32_t one = 1;
    if (*reinterpret_cast<const unsigned char*>(&one) != 1) return 2;
    cv::setNumThreads(1);
    std::uint32_t size[2];
    while (std::cin.peek() != std::char_traits<char>::eof()) {
        if (!std::cin.read(reinterpret_cast<char*>(size), sizeof size)) return 3;
        if (!size[0] || size[0] > 48 || !size[1] || size[1] > 48) return 4;
        cv::Mat_<cv::Vec3f> points(size[0], size[1]);
        const auto bytes = points.total() * sizeof(cv::Vec3f);
        if (!points.isContinuous() ||
            !std::cin.read(reinterpret_cast<char*>(points.data), bytes)) return 5;
        for (const auto& p : points) {
            if (p[0] == -1.f && p[1] == -1.f && p[2] == -1.f) continue;
            if (!(p[0] >= 0.f && p[1] >= 0.f && p[2] > 0.f) ||
                !(std::isfinite(p[0]) && std::isfinite(p[1]) && std::isfinite(p[2])))
                return 6;
        }
        std::int32_t filled;
        try {
            filled = vc::core::util::inpaintSurfaceHoles(points);
        } catch (const std::exception& e) {
            std::cerr << e.what() << '\n';
            filled = -1;
        }
        std::cout.write(reinterpret_cast<const char*>(&filled), sizeof filled);
        std::cout.write(reinterpret_cast<const char*>(points.data), bytes);
        if (!std::cout.flush()) return 7;
    }
    return std::cin.bad() ? 8 : 0;
}
