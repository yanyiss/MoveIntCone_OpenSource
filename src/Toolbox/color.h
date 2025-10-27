#pragma once
#include <cmath>
#include <algorithm>

struct RGB {
    double r, g, b;
};

struct HSL {
    double h; // ɫ�� [0, 360)
    double s; // ���Ͷ� [0, 1]
    double l; // ���� [0, 1]
};

// HSL ת RGB ��������
RGB hsl_to_rgb(const HSL& hsl);

RGB interpolate_color(double t);

#include <vector>
const std::vector<std::vector<double>> color_dataset = {
    {1.0, 0.0, 0.0},   
    {1.0, 0.8, 0.0},   
    {0.8, 1.0, 0.0},   
    {0.0, 1.0, 0.2},   
    {0.0, 1.0, 1.0},   
    {0.0, 0.4, 1.0},  
    {0.4, 0.0, 1.0},   
    {1.0, 0.0, 0.8},  
    {1.0, 0.6, 0.0},   
    {0.9, 0.0, 0.9}   
};