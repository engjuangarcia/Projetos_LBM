/*Two-Solid Conduction Code dimensional 1D
Vinicius Akyo Matsuda
  6   2   5    
      | 
  3-- 0 --1
      |
  7   4   8  

Os materiais foram alterados para Alumínio e Prata - J.P. Garcia
Propriedades retiradas do site MatWeb
*/


#include <stdio.h>
#include <stdlib.h>
#define _USE_MATH_DEFINES // for C
#include <math.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
#include<time.h>

//==========================================================================
// Inicialization of Global Variabes:
#define L 0.6
#define Lc 0.3
#define nx 499

double rho_s1, cp_s1, alpha_s1, K_s1;
double rho_s2, cp_s2, alpha_s2, K_s2;
double rho_s3, cp_s3, alpha_s3, K_s3;
double dt=0, tauT1, tauT2, tauT3, delta_t, tau_dt = 1.0; 
double rho_cp;
double Gama[nx+1];

//---Parâmetros do método:
double cs2 = 1.0/3.0;
int cx[3] = {0, 1, -1};
double w[3] = {2.0/3.0, 1.0/6.0, 1.0/6.0};
double cs2_dim, cx_dim[3];

//==========================================================================
int main(void){
    // ----------------- Variable Declaration:
    int i, j, k, step=0;
    int iprox, jprox, k_anti;
    int Neval, Nout;
    int I[nx+1];
    
    double Tinit, dx;
    double qwall_left, Twall_left, Twall_rigth;
    double error, error_T, tol;
    
    double x[nx+1];
    double T[nx+1], T_past[nx+1];
    double g[nx+1][9], gpos[nx+1][9], geq[9];
    double S, sum_1x, sum_2x, sum_3x;
  

    char FolderName[100] = {"Two_Solid_Conduction_Tau_cte"}, FolderName2[100], FileName[100], FileName2[100], Dir[200];
    FILE*resolucao;
    struct stat st = {0};

    clock_t start, end;

    //------------------ Initial Value:
    Tinit = 293.15; // [K] Initial Temperature

    //------------------ Solid Properties (Aluminium):
    rho_s1 = 2698.9;                  // [kg/m3] Aluminium Density
    K_s1 = 210;                       // [W/mK] Aluminium Thermal Condutivity       
    cp_s1 = 900;                    // [J/kgK] Aluminium Specific Heat
    alpha_s1 = K_s1/(rho_s1*cp_s1);   // [ms/2] Aluminium Thermal Difusivity    

    //------------------ Solid Properties (Silver):
    rho_s2 = 10491;                  // [kg/m3] Silver Density
    K_s2 = 419;                     // [W/mK] Silver Thermal Condutivity       
    cp_s2 = 234;                    // [J/kgK] Silver Specific Heat
    alpha_s2 = K_s2/(rho_s2*cp_s2);   // [ms/2] Silver Thermal Difusivity      

    //------------------  Spatial Discretization:
    dx = L/(nx+1);
    dt = 2.5e-3;
    delta_t = 50.0;
    Nout = delta_t/(dt);
    Neval = 1000;
    
    //------------------ Dimensionalization:
    cs2_dim = cs2 * ((dx*dx)/(dt*dt)); // [m2/s2]
    for(k=0; k<3; k++){
        cx_dim[k] = (double)cx[k] * (dx/dt);  // [m2/s]
    }

    //-------------- Spatial Vector:
    for (i=0; i<=nx; i++){
        x[i] = (i+0.5)*dx;
    }

    //----------------- Relaxation Times:
    tauT1 = alpha_s1/cs2_dim + 0.5*dt; // [s] Aluminium Relaxation Time
    tauT2 = alpha_s2/cs2_dim + 0.5*dt; // [s] Silver Relaxation Time

    //-------------- Fluid-Solid Matrix:
    rho_cp = (rho_s1*cp_s1 + rho_s2*cp_s2 + rho_s3*cp_s3)/3.;
    for (i=0; i<=nx; i++){
        if(x[i]<=Lc){
            I[i] = 0;
            Gama[i] = rho_s1*cp_s1/(rho_cp);
            
        }else{
            I[i] = 1;
            Gama[i] = rho_s2*cp_s2/(rho_cp);
        }
    }
    
    //------------------ Boundary Conditions:
    qwall_left = 1e4;     // [W/m2] Left wall heat flux
    Twall_left = 313.15;  // [K] Left wall Temperature
    Twall_rigth = 293.15; // [K] Rigth wall Temperature
    
    //----------------- Conjugate Heat Transfer Parameters:
    printf("\n =============================================================================================================================");
    printf("\n tauTc_dt = %lf || tauTs_dt = %lf || dt = %e [s] || dx = %e [m] ||", tauT1/dt, tauT2/dt, dt, dx);
    printf("\n rho_cp_C = %lf || rho_cp_S = %lf ||", (rho_s1*cp_s1)/rho_cp, (rho_s2*cp_s2)/rho_cp);
    printf("\n Enter any key to continue \n");
    getchar();
    printf(" ============================================================================================================================= \n");
    //----------------- Inicialization:
    for(i=0; i<=nx; i++){
        T[i] = Tinit;
        T_past[i] = Tinit;

        for(k=0; k<3; k++){
            // Energy Conservation:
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
        g[nx][2] = 2*w[1]*Twall_rigth*rho_cp - gpos[nx][1];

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
            sprintf(FileName2, "Two_solid_nx%d_step%d.csv", nx, step);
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
    sprintf(FileName,"Two_Solid1D_x%d_time=%.4lf.csv", nx, step*dt);
    strcat(strcat(FolderName, "/"), FileName);
    resolucao = fopen(FolderName,"w");
    fprintf(resolucao, " x [mm], y [mm], z [mm], T[K]\n");
    for (i=0; i<=nx;i++){
        fprintf(resolucao, "%.8lf, %d, %d, %.8lf \n", 1000*x[i], 0, 0, T[i]);
    }
    printf("\n |-------------------- Results Saved -----------------------| \n");
    return 0;
}

//==========================================================================
