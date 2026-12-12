#pragma once
#include <fmt/core.h>

#include <array>
#include <cmath>
#include <iostream>
#include <unordered_map>
#include <vector>

inline std::vector<float> add_vectors(const std::vector<float>& vec_a, const std::vector<float>& vec_b) {
    std::vector<float> vec(vec_a.size());
    if (!(vec_a.size() == vec_b.size())) {
        std::cerr << "Vector size not equal." << std::endl;
    }

    for (size_t i = 0; i < vec_a.size(); i++) {
        vec[i] = vec_a[i] + vec_b[i];
    }

    return vec;
}

inline std::vector<float> vector_scale(const std::vector<float>& vec_a, const float& k) {
    std::vector<float> vec(vec_a.size());

    for (size_t i = 0; i < vec_a.size(); i++) {
        vec[i] = vec_a[i] * k;
    }

    return vec;
}

inline std::vector<float> vector_scale(const std::vector<float>& vec_a, const int& k) {
    std::vector<float> vec(vec_a.size());

    for (size_t i = 0; i < vec_a.size(); i++) {
        vec[i] = vec_a[i] * float(k);
    }

    return vec;
}

inline std::vector<float> operator+(const std::vector<float>& lhs, const std::vector<float>& rhs) {
    return add_vectors(lhs, rhs);
}

inline std::vector<float> operator*(const std::vector<float>& lhs, const float& rhs) { return vector_scale(lhs, rhs); }

inline float distance_sq(const std::array<float, 3>& a, const std::array<float, 3>& b) {
    float dx = a[0] - b[0];
    float dy = a[1] - b[1];
    float dz = a[2] - b[2];
    return dx * dx + dy * dy + dz * dz;
}

inline float distance_sq(const std::vector<float>& vec_a, const std::vector<float>& vec_b) {
    float dist_sq = 0.0f;

    for (size_t i = 0; i < vec_a.size() && i < vec_b.size(); i++) {
        float dx = vec_a[i] - vec_b[i];
        dist_sq += dx * dx;
    }

    return dist_sq;
}

// Periodic minimum-image distances are handled by Cell::distance_sq(),
// which supports general triclinic cells and per-axis periodicity.
