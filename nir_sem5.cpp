#include <iostream>
#include <cmath>
#include <cstdlib>
#include <clocale>
#include <fstream>
#include <iomanip>

using namespace std;

#define NX 400
#define NY 400
#define NMAX (NX > NY ? NX : NY)
#define neqs 4          // (rho, rho*u, rho*v, e)

//const double gam = 5.0 / 3.0;
const double gam = 1.4;

double sign(double x)
{
    if (x > 0) {
        return 1.0;
    }
    if (x < 0) {
        return -1.0;
    }
    return 0.0;
}

double minmod(double a, double b)
{
    return 0.5 * (sign(a) + sign(b)) * fmin(fabs(a), fabs(b));
}

double** allocate_2d_d(int l, int m)
{
    double** a = NULL, * data = NULL;
    int i;

    a = (double**)malloc(l * sizeof(double*) + l * m * sizeof(double));

    if (a == NULL) {
        return NULL;
    }

    data = (double*)(a + l);
    for (i = 0; i < l; ++i) {
        a[i] = (double*)(data + i * m);
    }

    return a;
}

// Поле консервативных переменных: U[i][j][k], i - по x, j - по y
static double U[NX + 4][NY + 4][neqs];

// Рабочие массивы для одномерной прогонки (длина строки/столбца <= NMAX + 4)
double** U_line, ** U_1, ** V, ** F_half, ** Q;

// U = (rho, rho*u, rho*v, e), V = (rho, u, v, p)
void cons2prim(double* U, double* V)
{
    double d, u, v, e, p;

    d = U[0];
    u = U[1] / d;
    v = U[2] / d;
    e = U[3];
    p = (gam - 1.0) * (e - 0.5 * d * (u * u + v * v));

    V[0] = d;
    V[1] = u;
    V[2] = v;
    V[3] = p;
}

void prim2cons(double* V, double* U)
{
    double d, u, v, e, p;

    d = V[0];
    u = V[1];
    v = V[2];
    p = V[3];
    e = p / (gam - 1.0) + 0.5 * d * (u * u + v * v);

    U[0] = d;
    U[1] = d * u;
    U[2] = d * v;
    U[3] = e;
}

void cons2prim_all(double** U, double** V, int n)
{
    for (int i = 0; i < n + 4; ++i) {
        cons2prim(&U[i][0], &V[i][0]);
    }
}

// поток F (по x)
void flux(double* U, double* V, double* F)
{
    double d, u, v, e, p;

    d = V[0];
    u = V[1];
    v = V[2];
    p = V[3];
    e = U[3];

    F[0] = d * u;
    F[1] = d * u * u + p;
    F[2] = d * u * v;
    F[3] = (e + p) * u;
}

// максимальная скорость волн: dir = 0 - по x (u + c), dir = 1 - по y (v + c)
double timestep(int dir)
{
    double Uc[neqs], Vc[neqs], c, lambda_max = 0.0;

    for (int i = 2; i <= NX + 1; i++) {
        for (int j = 2; j <= NY + 1; j++) {
            for (int k = 0; k < neqs; k++) {
                Uc[k] = U[i][j][k];
            }
            cons2prim(Uc, Vc);
            c = sqrt(gam * Vc[3] / Vc[0]);
            lambda_max = fmax(lambda_max, fabs(Vc[1 + dir]) + c);
        }
    }
    return lambda_max;
}

void slopes(double** V, double dx, double** Q, int n)
{
    for (int k = 0; k < neqs; k++) {
        Q[0][k] = 0.0;
        Q[n + 3][k] = 0.0;
    }
    for (int i = 1; i < n + 3; i++) {
        for (int k = 0; k < neqs; k++) {
            Q[i][k] = minmod((V[i + 1][k] - V[i][k]) / dx, (V[i][k] - V[i - 1][k]) / dx);
        }
    }
}

void Fp(double* VL, double* VR, double* UL, double* UR, double* FL, double* FR, double* F)
{
    double SL, SR, S, uL, uR, cL, cR;

    uL = VL[1];
    cL = sqrt(gam * VL[3] / VL[0]);

    uR = VR[1];
    cR = sqrt(gam * VR[3] / VR[0]);

    SL = fmin(fabs(uL) - cL, fabs(uR) - cR);
    SR = fmax(fabs(uL) + cL, fabs(uR) + cR);

    S = fmax(SL, SR);

    for (int k = 0; k < neqs; k++) {
        F[k] = 0.5 * (FL[k] + FR[k] - S * (UR[k] - UL[k]));
    }
}

void grid(double x_min, double x_max, int n, double* x, double* dx)
{
    *dx = (x_max - x_min) / n;
    for (int i = 0; i < n + 4; i++) {
        x[i] = x_min + (i - 1.5) * (*dx);
    }
}

// 2D задача Римана, случай 6 (Liska, Wendroff; Lax, Liu): квадрат (0,1)x(0,1), 4 квадранта
void initial_conditions(double x_min, double x_max, double y_min, double y_max, double* x, double* y)
{
    double Vc[neqs];
    double xc = 0.5 * (x_min + x_max);
    double yc = 0.5 * (y_min + y_max);

    for (int i = 0; i < NX + 4; i++) {
        for (int j = 0; j < NY + 4; j++) {
            // Vc = (rho, u, v, p)
            if (x[i] <= xc && y[j] > yc) {          // верхний левый
                Vc[0] = 2.0; Vc[1] = 0.75;  Vc[2] = 0.5;  Vc[3] = 1.0;
                //Vc[0] = 0.5065; Vc[1] = 0.8939;  Vc[2] = 0.0;  Vc[3] = 0.35;
            }
            else if (x[i] > xc && y[j] > yc) {    // верхний правый
                Vc[0] = 1.0; Vc[1] = 0.75;  Vc[2] = -0.5; Vc[3] = 1.0;
                //Vc[0] = 1.1; Vc[1] = 0.0;  Vc[2] = 0.0; Vc[3] = 1.1;
            }
            else if (x[i] <= xc && y[j] <= yc) {  // нижний левый
                Vc[0] = 1.0; Vc[1] = -0.75; Vc[2] = 0.5;  Vc[3] = 1.0;
                //Vc[0] = 1.1; Vc[1] = 0.8939; Vc[2] = 0.8939;  Vc[3] = 1.1;
            }
            else {                                // нижний правый
                Vc[0] = 3.0; Vc[1] = -0.75; Vc[2] = -0.5; Vc[3] = 1.0;
                //Vc[0] = 0.5065; Vc[1] = 0.0; Vc[2] = 0.8939; Vc[3] = 0.35;
            }
            prim2cons(Vc, U[i][j]);
        }
    }
}

void boundary_conditions(double** U, int n)
{
    for (int k = 0; k < neqs; k++) {
        U[0][k] = U[1][k] = U[2][k];
        U[n + 3][k] = U[n + 2][k] = U[n + 1][k];
    }
}

// Одномерный оператор L: один шаг схемы (предиктор-корректор) вдоль строки из n ячеек.
// U_0 - строка консервативных переменных, нормальная скорость = компонента 1.
void L_operator(double** U_0, int n, double dx, double dt)
{
    double UL[neqs], UR[neqs], FL[neqs], FR[neqs], VL[neqs], VR[neqs];

    boundary_conditions(U_0, n);
    cons2prim_all(U_0, V, n);
    slopes(V, dx, Q, n);

    // predictor - 1st step
    for (int i = 2; i <= n + 1; i++) {
        for (int k = 0; k < neqs; ++k) {
            VR[k] = V[i][k] + 0.5 * dx * Q[i][k];
            VL[k] = V[i][k] - 0.5 * dx * Q[i][k];
        }
        prim2cons(VR, UR);
        prim2cons(VL, UL);

        flux(UR, VR, FR);
        flux(UL, VL, FL);

        for (int k = 0; k < neqs; k++) {
            U_1[i][k] = U_0[i][k] - dt / dx * (FR[k] - FL[k]);
        }
    }

    // predictor - 2nd step
    for (int i = 2; i <= n + 1; i++) {
        for (int k = 0; k < neqs; ++k) {
            U_1[i][k] = 0.5 * (U_1[i][k] + U_0[i][k]);
        }
    }

    boundary_conditions(U_1, n);

    // corrector
    for (int i = 0; i <= n + 2; i++) {
        cons2prim(&U_1[i][0], VL);
        cons2prim(&U_1[i + 1][0], VR);

        for (int k = 0; k < neqs; ++k) {
            VL[k] += 0.5 * dx * Q[i][k];
            VR[k] -= 0.5 * dx * Q[i + 1][k];
        }

        prim2cons(VL, UL);
        prim2cons(VR, UR);

        flux(UL, VL, FL);
        flux(UR, VR, FR);

        Fp(VL, VR, UL, UR, FL, FR, &F_half[i][0]);
    }

    for (int i = 2; i <= n + 1; ++i) {
        for (int k = 0; k < neqs; ++k) {
            U_1[i][k] = U_0[i][k] - dt / dx * (F_half[i][k] - F_half[i - 1][k]);
        }
    }

    boundary_conditions(U_1, n);

    for (int i = 0; i < n + 4; i++) {
        for (int k = 0; k < neqs; k++) {
            U_0[i][k] = U_1[i][k];
        }
    }
}

// U^{n+1/2} = Lx(U^n): прогонка по каждой строке j
void Lx(double dx, double dt)
{
    for (int j = 2; j <= NY + 1; j++) {
        for (int i = 0; i < NX + 4; i++) {
            for (int k = 0; k < neqs; k++) {
                U_line[i][k] = U[i][j][k];
            }
        }

        L_operator(U_line, NX, dx, dt);

        for (int i = 0; i < NX + 4; i++) {
            for (int k = 0; k < neqs; k++) {
                U[i][j][k] = U_line[i][k];
            }
        }
    }
}

// U^{n+1} = Ly(U^{n+1/2}): прогонка по каждому столбцу i.
// Поток G получается из F перестановкой компонент импульса (rho*u <-> rho*v).
void Ly(double dy, double dt)
{
    for (int i = 2; i <= NX + 1; i++) {
        for (int j = 0; j < NY + 4; j++) {
            U_line[j][0] = U[i][j][0];
            U_line[j][1] = U[i][j][2];
            U_line[j][2] = U[i][j][1];
            U_line[j][3] = U[i][j][3];
        }

        L_operator(U_line, NY, dy, dt);

        for (int j = 0; j < NY + 4; j++) {
            U[i][j][0] = U_line[j][0];
            U[i][j][1] = U_line[j][2];
            U[i][j][2] = U_line[j][1];
            U[i][j][3] = U_line[j][3];
        }
    }
}

int main()
{
    setlocale(LC_ALL, "Russian");
    double x_min = 0.0;
    double x_max = 1.0;
    double y_min = 0.0;
    double y_max = 1.0;
    double K = 0.25;
    double T = 0.3;
    double x[NX + 4], y[NY + 4];
    double t = 0;

    U_line = allocate_2d_d(NMAX + 4, neqs);
    U_1 = allocate_2d_d(NMAX + 4, neqs);
    V = allocate_2d_d(NMAX + 4, neqs);
    F_half = allocate_2d_d(NMAX + 4, neqs);
    Q = allocate_2d_d(NMAX + 4, neqs);

    int nstep = 0;

    double dx, dy;
    grid(x_min, x_max, NX, x, &dx);
    grid(y_min, y_max, NY, y, &dy);

    double dt;

    initial_conditions(x_min, x_max, y_min, y_max, x, y);

    while (t < T) {
        dt = K * fmin(dx / timestep(0), dy / timestep(1));
        if (t + dt > T) {
            dt = T - t;
        }

        Lx(dx, dt);   // U^{n+1/2} = Lx(U^n)
        Ly(dy, dt);   // U^{n+1}   = Ly(U^{n+1/2})

        t += dt;
        ++nstep;
        std::cout << "t = " << t << "\tstep #" << nstep << endl;
    }

    ofstream out("text_V.csv");
    out << setprecision(8);
    double Vc[neqs], Uc[neqs];
    for (int i = 2; i <= NX + 1; i++) {
        for (int j = 2; j <= NY + 1; j++) {
            for (int k = 0; k < neqs; k++) {
                Uc[k] = U[i][j][k];
            }
            cons2prim(Uc, Vc);
            out << x[i] << "\t" << y[j];
            for (int k = 0; k < neqs; k++) {
                out << "\t" << Vc[k];
            }
            out << endl;
        }
        out << endl;   // пустая строка между столбцами (удобно для gnuplot)
    }
    out.close();

    free(U_line);
    free(U_1);
    free(V);
    free(F_half);
    free(Q);

    return 0;
}