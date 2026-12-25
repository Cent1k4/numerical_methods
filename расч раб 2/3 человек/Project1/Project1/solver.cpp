#include "solver.h"
#include <cmath>
#include <algorithm>

using namespace std;

const double PI = 3.14159265358979323846;

const double XI = PI / 4.0;
const double MU1 = 1.0;
const double MU2 = 0.0;
const double BETA_RIGHT = 1.0; // 0.0, если справа ГУ 2-го рода

const double K1 = sqrt(2.0) * sin(XI);
const double K2 = cos(XI) * cos(XI);
const double Q1 = 1.0;
const double Q2 = XI * XI;
const double F1 = sin(2.0 * XI);
const double F2 = cos(XI);

double C_coeff[4];
double LAM1, LAM2;

void solveGauss4(double a[4][5], double res[4]) {
    for (int col = 0; col < 4; col++) {
        int pivot = col;
        for (int row = col + 1; row < 4; row++) {
            if (fabs(a[row][col]) > fabs(a[pivot][col])) {
                pivot = row;
            }
        }
        for (int j = col; j < 5; j++) {
            swap(a[col][j], a[pivot][j]);
        }

        for (int row = col + 1; row < 4; row++) {
            double factor = a[row][col] / a[col][col];
            for (int j = col; j < 5; j++) {
                a[row][j] -= factor * a[col][j];
            }
        }
    }

    for (int i = 3; i >= 0; i--) {
        double sum = a[i][4];
        for (int j = i + 1; j < 4; j++) {
            sum -= a[i][j] * res[j];
        }
        res[i] = sum / a[i][i];
    }
}

void initAnalytical() {
    LAM1 = sqrt(Q1 / K1);
    LAM2 = sqrt(Q2 / K2);

    double e1p = exp(LAM1 * XI);
    double e1m = exp(-LAM1 * XI);
    double e2p = exp(LAM2 * XI);
    double e2m = exp(-LAM2 * XI);
    double e2p_1 = exp(LAM2);
    double e2m_1 = exp(-LAM2);

    double mat[4][5] = {
        { 1.0, 1.0, 0.0, 0.0, MU1 - F1 / Q1 },
        { e1p, e1m, -e2p, -e2m, F2 / Q2 - F1 / Q1 },
        { K1 * LAM1 * e1p, -K1 * LAM1 * e1m, -K2 * LAM2 * e2p, K2 * LAM2 * e2m, 0.0 },
        { 0.0, 0.0, (K2 * LAM2 + BETA_RIGHT) * e2p_1, (-K2 * LAM2 + BETA_RIGHT) * e2m_1,
          MU2 - BETA_RIGHT * (F2 / Q2) }
    };

    solveGauss4(mat, C_coeff);
}

double uExact(double x) {
    if (x <= XI) {
        return C_coeff[0] * exp(LAM1 * x) + C_coeff[1] * exp(-LAM1 * x) + F1 / Q1;
    }
    return C_coeff[2] * exp(LAM2 * x) + C_coeff[3] * exp(-LAM2 * x) + F2 / Q2;
}

double calcA(int i, double h) {
    double xL = (i - 1) * h;
    double xR = i * h;
    if (xR <= XI) return K1;
    if (xL >= XI) return K2;
    return h / ((XI - xL) / K1 + (xR - XI) / K2);
}

double calcD(int i, double h) {
    double xL = (i - 0.5) * h;
    double xR = (i + 0.5) * h;
    if (xR <= XI) return Q1;
    if (xL >= XI) return Q2;
    return (Q1 * (XI - xL) + Q2 * (xR - XI)) / h;
}

double calcPhi(int i, double h) {
    double xL = (i - 0.5) * h;
    double xR = (i + 0.5) * h;
    if (xR <= XI) return F1;
    if (xL >= XI) return F2;
    return (F1 * (XI - xL) + F2 * (xR - XI)) / h;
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

    double kappa2 = K2 / (K2 + BETA_RIGHT * h);
    double nu2 = (MU2 * h) / (K2 + BETA_RIGHT * h);

    vector<double> v(n + 1, 0.0);
    v[n] = (nu2 + kappa2 * beta[n]) / (1.0 - kappa2 * alpha[n]);
    for (int i = n - 1; i >= 0; i--) {
        v[i] = alpha[i + 1] * v[i + 1] + beta[i + 1];
    }
    return v;
}

double calcError(int n, const vector<double>& v, double& maxX) {
    double h = 1.0 / n;
    double maxErr = -1.0;
    maxX = 0.0;
    for (int i = 0; i <= n; i++) {
        double x = i * h;
        double err = fabs(uExact(x) - v[i]);
        if (err > maxErr) {
            maxErr = err;
            maxX = x;
        }
    }
    return maxErr;
}