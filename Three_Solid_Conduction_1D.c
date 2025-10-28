/*Three-Solid Conduction Code dimensional 1D
Inspired by Vinicius Akyo Matsuda's
Two-Solid Conduction Code dimensional 1D
Created by JPGarcia

A ideia principal era começar atualizando o código
para criar algo como o Problema 2.9 do Livro do Lienhard.
O esquema que elaborei é o seguinte:

Twall_left----->.................................
                .         .           .         .
                .         .           .         .
                . Solid1  .  Solid2   . Solid3  .
                .  (Cu)   .   (Al)    . (Steel) .
                .         .           .         .
                .         .           .         .
                .         .           .         .
qwall_left----->.................................-----> Twall_right
                ^         ^           ^         ^
                |         |           |         |
                0         Lc1         Lc2       L
    
  */

#include <stdio.h>
#include <stdlib.h>
#define _USE_MATH_DEFINES // for C
#include <math.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include <time.h>

//==========================================================================
// Inicialization of Global Variables:
#define L 0.15 //Medida do Tamanho
#define Lc1 0.025
#define Lc2 0.10
#define nx 499

double rho_s1, cp_s1, alpha_s1, K_s1;
double rho_s2, cp_s2, alpha_s2, K_s2;
double rho_s3, cp_s3, alpha_s3, K_s3; // Novo sólido
double dt = 0, tauT1, tauT2, tauT3, delta_t, tau_dt = 1.0;
double rho_cp;
double Gama[nx+1];

//---Parâmetros do método:
double cs2 = 1.0/3.0;
int cx[3] = {0, 1, -1};
double w[3] = {2.0/3.0, 1.0/6.0, 1.0/6.0};
double cs2_dim, cx_dim[3];

//==========================================================================
int main(void) {
    // ----------------- Declaração de Variáveis:
    int i, j, k, step = 0;
    int iprox, jprox, k_anti;
    int Neval, Nout;
    int I[nx+1];
    
    double Tinit, dx;
    double qwall_left, Twall_left, Twall_right;
    double error, error_T, tol;
    
    double x[nx+1];
    double T[nx+1], T_past[nx+1];
    double g[nx+1][9], gpos[nx+1][9], geq[9];
    double S, sum_1x, sum_2x, sum_3x;

    char FolderName[100] = {"Three_Solid_Conduction_Tau_cte"}, FolderName2[100], FileName[100], FileName2[100], Dir[200];
    FILE* resolucao;
    struct stat st = {0};

    clock_t start, end;

    //------------------ Valor Inicial:
    Tinit = 293.15; // [K] Temperatura Inicial

    //------------------ Propriedades dos Sólidos:
    /* Pretendo manter as propriedades desses Sólidos: */
    rho_s1 = 8934.0;                  // [kg/m3] Densidade do Cobre
    K_s1 = 401.2;                       // [W/mK] Condutividade Térmica do Cobre       
    cp_s1 = 384.5;                      // [J/kgK] Calor Específico do Cobre
    alpha_s1 = K_s1 / (rho_s1 * cp_s1); // [m^2/s] Difusividade Térmica do Cobre
        //------------------ Propriedades dos Sólidos:
    rho_s2 = 2698.9;                   // [kg/m3] Densidade da Alumínio
    K_s2 = 210;                        // [W/mK] Condutividade Térmica da Alumínio     
    cp_s2 = 900;                       // [J/kgK] Calor Específico da Alumínio
    alpha_s2 = K_s2 / (rho_s2 * cp_s2); // [m^2/s] Difusividade Térmica da Alumínio
        //------------------ Propriedades dos Sólidos:
    rho_s3 = 7850;                    // [kg/m3] Densidade do Aço
    K_s3 = 50;                         // [W/mK] Condutividade Térmica do Aço       
    cp_s3 = 470;                       // [J/kgK] Calor Específico do Aço
    alpha_s3 = K_s3 / (rho_s3 * cp_s3); // [m^2/s] Difusividade Térmica do Aço
    
    // Espaço para adicionar as propriedades de um novo sólido
    
    //------------------ Discretização Espacial:
    dx = L / (nx + 1);
    dt = 2.5e-5;
    delta_t = 50.0;
    Nout = delta_t / dt;
    Neval = 1000;
    
    //------------------ Dimensionalização:
    cs2_dim = cs2 * ((dx * dx) / (dt * dt)); // [m^2/s^2]
    for (k = 0; k < 3; k++) {
        cx_dim[k] = (double) cx[k] * (dx / dt);  // [m/s]
    }

    //-------------- Vetor Espacial:
    for (i = 0; i <= nx; i++) {
        x[i] = (i + 0.5) * dx;
    }

    //----------------- Tempos de Relaxação:
    tauT1 = alpha_s1 / cs2_dim + 0.5 * dt; // [s] Tempo de Relaxação do Cobre
    tauT2 = alpha_s2 / cs2_dim + 0.5 * dt; // [s] Tempo de Relaxação da Alumínio
    tauT3 = alpha_s3 / cs2_dim + 0.5 * dt; // [s] Tempo de Relaxação do Aço
    
    //-------------- Matriz de Fluido-Sólido:
    /* O código criado para dois sólidos previa a possibilidade de um terceiro sólido
    ao que me parece. Porém, existia um único limite Lc para separar os sólidos.
    Vou alterar para Lc1 e Lc2, permitindo uma separação entre os 3 como esquematizado:
    
    .................................
    .         .           .         .
    .         .           .         .
    . Sólido1 .  Sólido2  . Sólido3 .
    .         .           .         .
    .         .           .         .
    .         .           .         .
    .         .           .         .
    .................................
    ^         ^           ^         ^
    |         |           |         |
    0         Lc1         Lc2       L
    
    */
    rho_cp = (rho_s1 * cp_s1 + rho_s2 * cp_s2 + rho_s3 * cp_s3)/3.;
    for (i = 0; i <= nx; i++) {
        if (x[i] <= Lc1) {
            I[i] = 0;
            Gama[i] = rho_s1 * cp_s1 / (rho_cp);
        } else if (x[i] <= Lc2 && x[i] > Lc1) {
            I[i] = 1;
            Gama[i] = rho_s2 * cp_s2 / (rho_cp);
        } else {
            I[i] = 2;
            Gama[i] = rho_s3 * cp_s3 / (rho_cp);
        }
    }
    
    //------------------ Condições de Contorno:
    qwall_left = 1e4;     // [W/m2] Fluxo de calor na parede esquerda
    Twall_left = 313.15;  // [K] Temperatura da parede esquerda
    Twall_right = 293.15; // [K] Temperatura da parede direita
    
    //----------------- Parâmetros de Transferência de Calor Conjugada:
    printf("\n =============================================================================================================================");
    printf("\n tauTc_dt = %lf || tauTs_dt = %lf || dt = %e [s] || dx = %e [m] ||", tauT1 / dt, tauT2 / dt, dt, dx);
    printf("\n rho_cp_C = %lf || rho_cp_S = %lf ||", (rho_s1 * cp_s1) / rho_cp, (rho_s2 * cp_s2) / rho_cp);
    printf("\n Pressione qualquer tecla para continuar \n");
    getchar();
    printf(" ============================================================================================================================= \n");
    
    //----------------- Inicialização:
    for(i=0; i<=nx; i++){
        T[i] = Tinit;
        T_past[i] = Tinit;

        for(k=0; k<3; k++){
            // Conservação da Energia:
            geq[k] = rho_cp*T[i]*w[k];
            g[i][k] = geq[k];
        }  
    }

    // Time step in which data will be saved:
    if (Nout%1000) Nout = Nout + (1000 - Nout%1000);
    if (stat(FolderName, &st) == -1)  mkdir(FolderName,0700);
    sprintf(FolderName2,"Transient_Conduction1D_dt%.1e_test", dt);
    strcpy(Dir, FolderName);
    strcat(strcat(Dir, "/"), FolderName2);
    if (stat(Dir, &st) == -1) mkdir(Dir,0700);
    strcpy(FolderName2, Dir);

    //----------------- Simulation:
    tol = 1e-6;  
    error = 1e5;
    start = clock();
    while(error > tol){
        /*--------------------- Energy ----------------------*/
        // Collision (BGK):
        for(i=0; i<=nx; i++){
            sum_1x = 0;
            sum_2x = 0;
            sum_3x = 0;
            for(k=0; k<3; k++){
                iprox = i + cx[k];

                if (iprox < 0) iprox = 0;
                if (iprox > nx) iprox = nx;
                
                geq[k] = rho_cp*T[i]*w[k]; // Equilibrium Distribution Function Energy
                    
                sum_1x = sum_1x + cx_dim[k]*(g[i][k] - geq[k]);
                sum_2x = sum_2x + w[k]*cx_dim[k]/Gama[iprox];
                sum_3x = sum_3x + w[k]*cx_dim[k]*Gama[iprox];
            }

            if (I[i] == 0){
                S = Gama[i]*((1 - 0.5*(dt/tauT1)))*(sum_1x*sum_2x)/(cs2_dim*dt); // Source Term Energy
                for(k=0; k<3; k++){
                    gpos[i][k] = g[i][k] + (dt/tauT1)*(geq[k] - g[i][k]) + w[k]*dt*S; // Pos-Collision Distribution Function Energy
                }
            } else if (I[i] == 1){
                S = Gama[i]*((1 - 0.5*(dt/tauT2)))*(sum_1x*sum_2x)/(cs2_dim*dt); // Source Term
                for(k=0; k<3; k++){
                    gpos[i][k] = g[i][k] + (dt/tauT2)*(geq[k] - g[i][k]) + w[k]*dt*S; // Pos-Collision Distribution Function Energy
                }
            }
            else {
                S = Gama[i]*((1 - 0.5*(dt/tauT3)))*(sum_1x*sum_2x)/(cs2_dim*dt); // Source Term
                for(k=0; k<3; k++){
                    gpos[i][k] = g[i][k] + (dt/tauT3)*(geq[k] - g[i][k]) + w[k]*dt*S; // Pos-Collision Distribution Function Energy
                }
            } 
        }

        // Streaming:
        for(i=0; i<=nx; i++){
            for(int k=0; k<3; k++){
                iprox = i + cx[k];
                if (iprox >= 0 && iprox <= nx){
                    g[iprox][k] = gpos[i][k];
                }
            }
        }

            
        // No Slip-Boundary Condition:
        //------- Left Wall:
        // g[0][1] = rho_cp*(dt/dx)*(qwall_left/Gama[0]*rho_cp) + gpos[0][2];
        g[0][1] = 2*w[2]*Twall_left*rho_cp - gpos[0][2];

        //------- Adiabatic (Energy):
        g[nx][2] = 2*w[1]*Twall_right*rho_cp - gpos[nx][1];

        // Macroscopic Quantities:
        for(i=0; i<=nx; i++){
            T[i] = (g[i][0] + g[i][1] + g[i][2])/rho_cp;
        }           
    

        if (step%Neval == 0){
            end = clock();
            double duration = (double)(end - start)/CLOCKS_PER_SEC;
            
            error_T = 0.0;
            for(i=0; i<=nx; i++){
                if (error_T < fabs(T[i] - T_past[i])){
                    error_T = fabs(T[i] - T_past[i]);
                }
                T_past[i] = T[i];
            }
            error = error_T;
            printf("\n Tempo = %f [s] || error = %.10lf || Time = %f || T0 = %.4lf", dt*step, error, duration, T[(nx+1)/2]);
            if (error > 100){
                break;
            }
            start = clock();
        } 

        if(step%Nout == 0){
            strcpy(Dir, FolderName2);
            sprintf(FileName2, "Three_solid_nx%d_step%d.csv", nx, step);
            strcat(strcat(Dir, "/"), FileName2);
            resolucao = fopen(Dir,"w");
            Dir[0] = '\0';
            fprintf(resolucao, "x [mm], y [mm], z [mm], T[K]\n");
            for (i=0; i<=nx;i++){
                fprintf(resolucao, "%.15lf, %d, %d, %.15lf \n", 1000*x[i], 0, 0, T[i]);
            }
            fclose(resolucao);
        }

        step++;
    }

    printf("\n Time : %f|| Mid Temperature : %.4lf", dt*step, T[(nx+1)/2]);

    //-------------- Salvando os Resultados em CSV:
    printf("\n |------------ Saving the results in a CSV File ------------|");
    sprintf(FileName,"Three_Solid1D_x%d_time=%.4lf.csv", nx, step*dt);
    strcat(strcat(FolderName, "/"), FileName);
    resolucao = fopen(FolderName,"w");
    fprintf(resolucao, " x [mm], y [mm], z [mm], T[K]\n");
    for (i=0; i<=nx;i++){
        fprintf(resolucao, "%.8lf, %d, %d, %.8lf \n", 1000*x[i], 0, 0, T[i]);
    }
    printf("\n |-------------------- Results Saved -----------------------| \n");
    printf("tauT1 = %lf, tauT2 = %lf, tauT3 = %lf\n", tauT1, tauT2, tauT3);
    printf("alpha_s1 = %e, alpha_s2 = %e, alpha_s3 = %e\n", alpha_s1, alpha_s2, alpha_s3);
    printf("dx = %lf, dt = %lf, ratio = %lf\n", dx, dt, alpha_s1 * dt / (dx * dx));

    return 0;
}

//==========================================================================
