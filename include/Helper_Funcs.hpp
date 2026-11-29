#pragma once
#include <iostream>
#include <string>
#include <fstream>
#include <vector>
#include <sstream>
#include <cmath>
#include <limits>
#include <stdexcept>




class Helper_Funcs {
public:
    Helper_Funcs();
    ~Helper_Funcs();

    template <typename T>
    static void printVector(std::vector<T> vec) {
        std::cout << "[" << vec[0] << ", ";
        for (int i = 1; i < vec.size() - 1; i++) {
            std::cout << vec[i] << ", ";
        }
        std::cout << vec[vec.size() - 1] << "]" << std::endl;
    }

    static double sumVector(std::vector<double> vec, int start, int end) {
        double sum = 0.0;
        for (int i = start; i < end; i++) {
            sum += vec[i];
        }
        return sum;
    }

    static std::vector<std::string> split(std::string str, char delimiter) {
        std::vector<std::string> tokens;
        std::stringstream ss(str);
        std::string item;

        while (std::getline(ss, item, delimiter)) {
            tokens.push_back(item);
        }

        return tokens;
    }

    static double lambert_w_b1(double z)
    {
        constexpr double inv_e = 0.3678794411714423;
        constexpr double e = 2.718281828459045;

        if (!std::isfinite(z) || z < -inv_e || z >= 0.0)
            throw std::domain_error("lambertWm1 requires -1/e <= z < 0");

        if (z == -inv_e)
            return -1.0;

        double p = 1.0 + e * z;

        // Series expansion near the branch point.
        if (p < 0.05)
        {
            double q = std::sqrt(2.0 * p);

            return -1.0 - q
                - q * q / 3.0
                - 11.0 * q * q * q / 72.0
                - 43.0 * q * q * q * q / 540.0
                - 769.0 * q * q * q * q * q / 17280.0
                - 221.0 * q * q * q * q * q * q / 8505.0;
        }

        double L1 = std::log(-z);
        double L2 = std::log(-L1);

        double w = L1 - L2 + L2 / L1;

        double log_neg_z = std::log(-z);

        for (int i = 0; i < 100; ++i)
        {
            double f = w + std::log(-w) - log_neg_z;
            double fp = 1.0 + 1.0 / w;
            double fpp = -1.0 / (w * w);

            double denom = 2.0 * fp * fp - f * fpp;

            if (denom == 0.0 || !std::isfinite(denom))
                break;

            double delta = 2.0 * f * fp / denom;
            double next = w - delta;

            if (!std::isfinite(next) || next > -1.0)
                break;

            w = next;

            if (std::abs(delta) <=
                4.0 * std::numeric_limits<double>::epsilon()
                * std::max(1.0, std::abs(w)))
            {
                return w;
            }
        }

        return w;
    }
private:

};

Helper_Funcs::Helper_Funcs() {}

Helper_Funcs::~Helper_Funcs() {}
