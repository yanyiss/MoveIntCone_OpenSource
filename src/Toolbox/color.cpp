#include "color.h"

RGB hsl_to_rgb(const HSL& hsl) {
    double h = hsl.h;
    double s = hsl.s;
    double l = hsl.l;

    h = std::fmod(h, 360.0f);
    if (h < 0) h += 360.0f;

    double c = (1 - std::abs(2 * l - 1)) * s;
    double x = c * (1 - std::abs(std::fmod(h / 60.0f, 2) - 1));
    double m = l - c / 2;

    double r, g, b;
    if (h < 60) {
        r = c; g = x; b = 0;
    }
    else if (h < 120) {
        r = x; g = c; b = 0;
    }
    else if (h < 180) {
        r = 0; g = c; b = x;
    }
    else if (h < 240) {
        r = 0; g = x; b = c;
    }
    else if (h < 300) {
        r = x; g = 0; b = c;
    }
    else {
        r = c; g = 0; b = x;
    }

    RGB rgb;
    rgb.r = r + m;
    rgb.g = g + m;
    rgb.b = b + m;
    return rgb;
}

#ifndef USE_HSL
RGB interpolate_color(double t) {
    t = std::clamp(t, -1.0, 1.0);

    HSL hsl;
    hsl.s = 1.0f; 
    hsl.l = 0.5f; 

    if (t <= 0.0f) {
        hsl.h = 240.0f - 180.0f * (t + 1.0f);
    }
    else {
        hsl.h = 60.0f - 60.0f * t;
    }

    return hsl_to_rgb(hsl);
}
#else
RGB interpolate_color(double t) {
    t = std::clamp(t, -1.0, 1.0);
    if (t < 0)
    {
        RGB rgb;
        rgb.r = -t; rgb.g = 1 + t; rgb.b = 1 + t;
        return rgb;
    }
    else
    {
        RGB rgb;
        rgb.r = 1; rgb.g = 1 - t; rgb.b = 0;
        return rgb;
    }

}
#endif