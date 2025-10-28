/*
Solve the one-dimensional 
problem with convective boundary condition.
Created by JPGarcia
*/

/*
The scheme to the problem is:

Tamb      ----->...........
                .         .
                .         .
                . Wall    .
                .(T0)     .
                .         .
                .         .
                .         .
                ...........
                ^         ^
                |         |
                0         100mm
*/

#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#define nx 100      // Number of lattice points
#define nt 1000     // Number of time steps
#define alpha 0.01  // Thermal diffusivity
#define dx 1.0      // Lattice spacing
#define dt 1.0      // Time step
#define t_ambient 25.0 // Ambient temperature
#define h 0.1       // Convective heat transfer coefficient
#define cs2 1/3     // Square Sound Speed
#define tau (alpha/cs2+0.5*dt)  // Relaxation time


void initialize(double f1[], double f2[], double T[]);
void collision(double f1[], double f2[], double T[]);
void streaming(double f1[], double f2[]);
void apply_boundary_conditions(double f1[], double f2[], double T[]);
void output_results(double T[], int step);

int main() {
    double f1[nx], f2[nx], T[nx];

    // Create output directory
    mkdir("output", 0777);

    initialize(f1, f2, T);
    
    for (int step = 0; step < nt; step++) {
        collision(f1, f2, T);
        streaming(f1, f2);
        apply_boundary_conditions(f1, f2, T);
        if (step % 100 == 0) output_results(T, step);
    }
    
    return 0;
}

void initialize(double f1[], double f2[], double T[]) {
    for (int i = 0; i < nx; i++) {
        T[i] = 20.0;  // Initial temperature
        f1[i] = f2[i] = T[i] / 2.0;
    }
}

void collision(double f1[], double f2[], double T[]) {
    double feq;
    for (int i = 0; i < nx; i++) {
        feq = T[i] / 2.0;
        f1[i] += -(f1[i] - feq) / tau;
        f2[i] += -(f2[i] - feq) / tau;
    }
}

void streaming(double f1[], double f2[]) {
    for (int i = nx - 1; i > 0; i--) {
        f1[i] = f1[i - 1];
    }
    for (int i = 0; i < nx - 1; i++) {
        f2[i] = f2[i + 1];
    }
}

void apply_boundary_conditions(double f1[], double f2[], double T[]) {
    // Convective boundary at x = 0
    double q_conv = h * (T[0] - t_ambient);
    f2[0] = f1[0] - 2 * q_conv;
    
    // No-flux boundary at x = nx-1 (insulated)
    f1[nx - 1] = f2[nx - 1];
    
    // Update macroscopic temperature
    for (int i = 0; i < nx; i++) {
        T[i] = f1[i] + f2[i];
    }
}

void output_results(double T[], int step) {
    char filename[100];
    sprintf(filename, "output/temperature_%d.csv", step);
    FILE *file = fopen(filename, "w");
    if (file == NULL) {
        printf("Error opening file %s\n", filename);
        return;
    }
    fprintf(file, "Length [mm],Temperature [ºC] \n");
    for (int i = 0; i < nx; i++) {
        fprintf(file, "%d,%f\n", i, T[i]);
    }
    fclose(file);
    printf("Step %d: Output written to %s\n", step, filename);
}