#include "solver.h"
#include <cmath>

using namespace std;

const double PI = 3.14159265358979323846;

const double XI = PI / 4.0;
const double MU1 = 1.0;
const double MU2 = 0.0;

double k1(double x) { return sqrt(2.0) * sin(x); }
double k2(double x) { return cos(x) * cos(x); }
double q1(double x) { return 1.0; }
double q2(double x) { return x * x; }
double f1(double x) { return sin(2.0 * x); }
double f2(double x) { return cos(x); }

double calcA(int i, double h) {
    if (i == 1) return 0.0;
    double xL = (i - 1) * h;
    double xR = i * h;
    if (xR <= XI) return k1(0.5 * (xL + xR));
    if (xL >= XI) return k2(0.5 * (xL + xR));
    double part1 = (XI - xL) / k1(0.5 * (xL + XI));
    double part2 = (xR - XI) / k2(0.5 * (XI + xR));
    return h / (part1 + part2);
}

double calcD(int i, double h) {
    double xL = (i - 0.5) * h;
    double xR = (i + 0.5) * h;
    if (xR <= XI) return q1(i * h);
    if (xL >= XI) return q2(i * h);
    double part1 = q1(0.5 * (xL + XI)) * (XI - xL);
    double part2 = q2(0.5 * (XI + xR)) * (xR - XI);
    return (part1 + part2) / h;
}

double calcPhi(int i, double h) {
    double xL = (i - 0.5) * h;
    double xR = (i + 0.5) * h;
    if (xR <= XI) return f1(i * h);
    if (xL >= XI) return f2(i * h);
    double part1 = f1(0.5 * (xL + XI)) * (XI - xL);
    double part2 = f2(0.5 * (XI + xR)) * (xR - XI);
    return (part1 + part2) / h;
}

vector<double> solveNumeric(int n) {
    double h = 1.0 / n;
    vector<double> alpha(n + 1, 0.0);
    vector<double> beta(n + 1, 0.0);

    alpha[1] = 0.0;
    beta[1] = MU1;

    for (int i = 1; i < n; i++) {
        double ai = calcA(i, h);
        double ai1 = calcA(i + 1, h);
        double di = calcD(i, h);
        double phii = calcPhi(i, h);

        double A = ai / (h * h);
        double B = ai1 / (h * h);
        double C = (ai + ai1) / (h * h) + di;

        double denom = C - A * alpha[i];
        alpha[i + 1] = B / denom;
        beta[i + 1] = (phii + A * beta[i]) / denom;
    }

    vector<double> v(n + 1, 0.0);
    v[n] = MU2;
    for (int i = n - 1; i >= 0; i--) {
        v[i] = alpha[i + 1] * v[i + 1] + beta[i + 1];
    }
    return v;
}

double calcEps2(int n, const vector<double>& v, const vector<double>& v2, double& maxX) {
    double h = 1.0 / n;
    double maxDiff = -1.0;
    maxX = 0.0;
    for (int i = 0; i <= n; i++) {
        double diff = fabs(v[i] - v2[2 * i]);
        if (diff > maxDiff) {
            maxDiff = diff;
            maxX = i * h;
        }
    }
    return maxDiff;
}