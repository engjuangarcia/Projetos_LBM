//=================================================================================================================================================
// CANAL ESCOAMENTO SUBCRÍTICO DESENVOLVIDO POR JUAN
// O código foi desenvolvido tomando como base o código TC_placas_prop_var_Julia.c e SCWR_completo.c,
// Modificando e criando soluções para o problema em questão.
//=================================================================================================================================================
#include <stdio.h>
#include <stdlib.h>
#define _USE_MATH_DEFINES // for C
#include <math.h>
#include <string.h>
#include <sys/types.h>
#include <sys/stat.h>
#include <unistd.h>
//=================================================================================================================================================
//Variáveis globais:
#define L 0.1    // [m] Comprimento total do canal
#define H 0.008 // [m] Altura do canal 
#define nx 200   // Numero de Elementos na direção x
#define ny 100   // Numero de Elementos na direção y

//Variáveis de output:
char text[50], nome_arquivo[100],principal[100] = {"Canal_Escoamento_Subcrítico_Juan"}; 
FILE*resolucao;

//Parâmetros do método:
double cs2 = 1.0/3.0;
int cx[9] = {0, 1, 0, -1,  0, 1, -1, -1,  1};
int cy[9] = {0, 0, 1,  0, -1, 1,  1, -1, -1};
double w[9] = {4.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0};
double cs2_dim, cx_dim[9], cy_dim[9];
double f[ny+1][nx+1][9], fpos[ny+1][nx+1][9], feq[ny+1][nx+1][9];              
double g[ny+1][nx+1][9], gpos[ny+1][nx+1][9], geq[ny+1][nx+1][9];  
int opp[9] = {0, 3, 4, 1, 2, 7, 8, 5, 6};//vetor com direções opostas
double x[nx+1], y[ny+1];
double rho[ny+1][nx+1], T[ny+1][nx+1],T_old[ny+1][nx+1], ux[ny+1][nx+1], uy[ny+1][nx+1];
double vel[ny+1][nx+1],tau_f[ny+1][nx+1],tauT[ny+1][nx+1],cp_f[ny+1][nx+1],rhot[ny+1][nx+1],K_f[ny+1][nx+1],alpha_f[ny+1][nx+1],nu_f[ny+1][nx+1];
double Q[ny+1][nx+1];
double dx, dt;
double Sigma[ny+1][nx+1];

int main()
{   
    //Controle do tempo de simulação:
    double tol = 1e-8;//tolerância para regime permanente
    int Nwri = 2000;//taxa de saída de dados

    //Discretizadores:
    dt = 2e-3;//s
    dx = 1e-4;//m
    
    //Condições de contorno:
    double u_in = 0.005;//Velocidade de entrada do fluido (m/s)
    double T_in = 80.0+273.15;//Temperatura de entrada do fluido (K)
    double q = 50000.0;;//W/m2

    //Densidades (kg/m3)(Fluido Utilizado = Água):
    double rho_f = 988.03;

    //Dimensionalizando velocidade do som ao quadrado e velocidades das partículas:
    cs2_dim = cs2 * ((dx*dx)/(dt*dt)); 
    for(int k=0; k<9; k++){
        cx_dim[k] = (double)cx[k] * (dx/dt);
        cy_dim[k] = (double)cy[k] * (dx/dt);
    }

    //Vetores Espaciais:
    for (int j=0;j <=ny; j++){
        y[j] = (j+0.5)*dx;
    }
    for (int i=0;i <=nx; i++){
        x[i] = (i+0.5)*dx;
    }

    //  Não é necessário montar uma Matriz de Identificação para as Interfaces
    
    //Inicialização (em equilíbrio):
    for(int i=0; i<=nx; i++){
        for(int j=0; j<=ny; j++){

            // Variáveis do Fluido:
                rho[j][i] = rho_f;   
                ux[j][i] = u_in;  
                uy[j][i] = 0.0;     
                vel[j][i] = sqrt(uy[j][i]*uy[j][i] + ux[j][i]*ux[j][i]);
                nu_f[j][i] = 5.53121e-7;
                tau_f[j][i] = nu_f[j][i]/cs2_dim + 0.5*dt;

            // Variáveis da Temperatura:    
                T[j][i] = 50+273;   
                T_old[j][i] = 50+273;
                cp_f[j][i] = 4181;
                K_f[j][i] = 0.6406;
                alpha_f[j][i] = K_f[j][i]/(rho[j][i]*cp_f[j][i]);
                tauT[j][i] = alpha_f[j][i]/cs2_dim + 0.5*dt;
                Sigma[j][i] = 1/(rho[j][i]*cp_f[j][i]);
                rhot[j][i] = rho_f;
            
                double u_u = ux[j][i]*ux[j][i] + uy[j][i]*uy[j][i];

                for(int k=0; k<9; k++){
                
                    double u_c = ux[j][i]*cx_dim[k] + uy[j][i]*cy_dim[k];

                    // Função de distribuição de densidades:
                    feq[j][i][k] = rho[j][i]*w[k]*(1 + u_c/cs2_dim + (u_c*u_c)/(2*cs2_dim*cs2_dim) - u_u/(2*cs2_dim));
                    f[j][i][k] = feq[j][i][k];

                    //Função de distribuição de temperaturas:
                    geq[j][i][k] = T[j][i]*w[k]*(1 + u_c/cs2_dim + (u_c*u_c)/(2*cs2_dim*cs2_dim) - u_u/(2*cs2_dim));
                    g[j][i][k] = geq[j][i][k];
                
            }
        }
    }

    //Matriz de relaxação para a transferência de calor (MRT):
    double Sg[9];
    Sg[0] = 1.0/dt;
    Sg[1] = 1.0/dt;
    Sg[2] = 1.0/dt;
    Sg[3] = 1.0/tauT[0][0];//deve ser alterado no looping principal
    Sg[4] = 1.0/dt;
    Sg[5] = 1.0/tauT[0][0];//deve ser alterado no looping principal
    Sg[6] = 1.0/dt;
    Sg[7] = 1.0/dt;
    Sg[8] = 1.0/dt;

    //Matriz de relaxação para escoamento:
    double Sf[9];
    Sf[0] = 1.0/dt;
    Sf[1] = 1.0/dt;
    Sf[2] = 1.0/dt;
    Sf[3] = 1.0/dt;
    Sf[5] = 1.0/dt;
    Sf[6] = 1.0/dt;
    Sf[7] = 1.0/tau_f[0][0];
    Sf[8] = Sf[7];
    Sf[4] = (3.0/dt)*((2.0/dt - Sf[7])/(3.0/dt - Sf[7]));

    // ===============================================================
    //                           IMPLEMENTANDO O MRT:
    // ===============================================================
    
    //Matrizes para o MRT:
double M[9][9]={{+1.0,+1.0,+1.0,+1.0,+1.0,+1.0,+1.0,+1.0,+1.0},
                {-4.0,-1.0,-1.0,-1.0,-1.0,+2.0,+2.0,+2.0,+2.0},
                {+4.0,-2.0,-2.0,-2.0,-2.0,+1.0,+1.0,+1.0,+1.0},
                {+0.0,+1.0,+0.0,-1.0,+0.0,+1.0,-1.0,-1.0,+1.0},
                {+0.0,-2.0,+0.0,+2.0,+0.0,+1.0,-1.0,-1.0,+1.0},
                {+0.0,+0.0,+1.0,+0.0,-1.0,+1.0,+1.0,-1.0,-1.0},
                {+0.0,+0.0,-2.0,+0.0,+2.0,+1.0,+1.0,-1.0,-1.0},
                {+0.0,+1.0,-1.0,+1.0,-1.0,+0.0,+0.0,+0.0,+0.0},
                {+0.0,+0.0,+0.0,+0.0,+0.0,+1.0,-1.0,+1.0,-1.0}};
    
double Minv[9][9]={{+1.0/9.0,-1.0/9.0 ,+1.0/9.0 ,   +0.0   ,   +0.0    ,   +0.0   ,   +0.0    ,+0.0      ,   +0.0},
                       {+1.0/9.0,-1.0/36.0,-1.0/18.0,1.0/6.0 ,-1.0/6.0 ,   +0.0   ,   +0.0    ,+1.0/4.0,   +0.0},
                       {+1.0/9.0,-1.0/36.0,-1.0/18.0,   +0.0   ,   +0.0    ,+1.0/6.0,-1.0/6.0 ,-1.0/4.0,   +0.0},
                       {+1.0/9.0,-1.0/36.0,-1.0/18.0,-1.0/6.0,+1.0/6.0 ,   +0.0   ,   +0.0    ,+1.0/4.0,   +0.0},
                       {+1.0/9.0,-1.0/36.0,-1.0/18.0,   +0.0   ,   +0.0    ,-1.0/6.0,+1.0/6.0 ,-1.0/4.0,   +0.0},
                       {+1.0/9.0,+1.0/18.0,+1.0/36.0,+1.0/6.0,+1.0/12.0,+1.0/6.0,+1.0/12.0,   +0.0   ,+1.0/4.0},
                       {+1.0/9.0,+1.0/18.0,+1.0/36.0,-1.0/6.0,-1.0/12.0,+1.0/6.0,+1.0/12.0,   +0.0   ,-1.0/4.0},
                       {+1.0/9.0,+1.0/18.0,+1.0/36.0,-1.0/6.0,-1.0/12.0,-1.0/6.0,-1.0/12.0,   +0.0   ,+1.0/4.0},
                       {+1.0/9.0,+1.0/18.0,+1.0/36.0,+1.0/6.0,+1.0/12.0,-1.0/6.0,-1.0/12.0,   +0.0   ,-1.0/4.0}};

for (int k=0;k<=8;k++){
        M[0][k] = M[0][k];
        M[1][k] = M[1][k]*(dx/dt)*(dx/dt);
        M[2][k] = M[2][k]*(dx/dt)*(dx/dt)*(dx/dt)*(dx/dt);
        M[3][k] = M[3][k]*(dx/dt);
        M[4][k] = M[4][k]*(dx/dt)*(dx/dt)*(dx/dt);
        M[5][k] = M[5][k]*(dx/dt);
        M[6][k] = M[6][k]*(dx/dt)*(dx/dt)*(dx/dt);
        M[7][k] = M[7][k]*(dx/dt)*(dx/dt);
        M[8][k] = M[8][k]*(dx/dt)*(dx/dt);

        Minv[k][0] = Minv[k][0];
        Minv[k][1] = Minv[k][1]/((dx/dt)*(dx/dt));
        Minv[k][2] = Minv[k][2]/((dx/dt)*(dx/dt)*(dx/dt)*(dx/dt));
        Minv[k][3] = Minv[k][3]/((dx/dt));
        Minv[k][4] = Minv[k][4]/((dx/dt)*(dx/dt)*(dx/dt));
        Minv[k][5] = Minv[k][5]/((dx/dt));
        Minv[k][6] = Minv[k][6]/((dx/dt)*(dx/dt)*(dx/dt));
        Minv[k][7] = Minv[k][7]/((dx/dt)*(dx/dt));
        Minv[k][8] = Minv[k][8]/((dx/dt)*(dx/dt));
    }

    //Plotando valores iniciais:
    strcpy(nome_arquivo,principal);
    sprintf(text, "%d", 0);   
    strcat(nome_arquivo, text);
    strcat(nome_arquivo, ".csv");
    resolucao = fopen(nome_arquivo,"w");
    nome_arquivo[0] = '\0';
    fprintf(resolucao, "x, y, z, ux,uy,vel,T,rho,tau_f,tauT_H2O,tauT_cu\n");
    for (int j=0;j<=ny;j++){
        for (int i=0;i<=nx;i++){
           fprintf(resolucao, "%.12f, %.12f, %d, %.12f,%.12f,%.12f,%.12f,%.12f,%.5f,%.5f\n",x[i],y[j],0,ux[j][i],uy[j][i],vel[j][i],T[j][i],rho[j][i],tauT[1][1]/dt,tauT[(ny+1)/2][(nx+1)/2]/dt);
        }
    }
    fclose(resolucao);
    //==========================================================================
    //Printando no prompt dados da simulação:
	printf("\n ===========================================================================");
	printf("\n Canal Escoamento Subcrítico - Metodo de Lattice Boltzmann dimensional");
	printf("\n ===========================================================================");
	printf("\n tau_f* = %f | tau_T_f* = %f | dt = %.5f | dx = %.5f  ",tau_f[1][1]/dt,tauT[1][1]/dt,dt,dx);
	printf("\n ===========================================================================");
	printf("\n Pressione enter para iniciar...");
	getchar();
	printf("\n Progresso: \n");

    //Guardando em .csv:
    strcpy(nome_arquivo,principal);
    strcat(nome_arquivo, "dados.csv");
    resolucao = fopen(nome_arquivo,"w");
    fprintf(resolucao,"\n ===========================================================================");
    fprintf(resolucao,"\n Canal Escoamento Subcrítico  - Metodo de Lattice Boltzmann dimensional");
    fprintf(resolucao,"\n ===========================================================================");
    fprintf(resolucao,"\n  dt = %.12f | dx = %.2f K | L = %.2f K | H = %f | nx=%d | ny=%d",dt,dx,L,H,nx,ny);
    fprintf(resolucao,"\n ===========================================================================");
    fclose(resolucao);
    //==========================================================================
    
    //Looping principal:
    double erro=10.0;
    int time = 0;
   	while (erro > tol){
    	time += 1;
        //-----------------------------------------------------------------------------------------------------------------------------------------
        //Escoamento:
        //-----------------------------------------------------------------------------------------------------------------------------------------
       //Colisão MRT para escoamento:
        for (int i=0;i<=nx;i++) for (int j=0;j<=ny;j++){
            double  u_u = ux[j][i]*ux[j][i] + uy[j][i]*uy[j][i];

            //Ajustando matriz de relaxação:
            Sf[7] = 1.0/tau_f[j][i];
            Sf[8] = Sf[7];
            Sf[4] = (3.0/dt)*((2.0/dt - Sf[7])/(3.0/dt - Sf[7]));

            //Calculando feq e Sfi:
            double Sfi[9];
            for (int k=0;k<=8;k++){
                double u_c = ux[j][i]*cx_dim[k] + uy[j][i]*cy_dim[k];
                feq[j][i][k] = rho[j][i]*w[k]*(1 + u_c/cs2_dim + (u_c*u_c)/(2*cs2_dim*cs2_dim) - u_u/(2*cs2_dim)); // Função de Equilibrio
            }
            //Passando para espaço dos momentos e computando colisão:
            double mf[9],mfeq[9],mF[9],mfpos[9];
            for (int k=0;k<=8;k++){
                //Passando para espaço dos momentos:
                mf[k]=M[k][0]*f[j][i][0]+M[k][1]*f[j][i][1]+M[k][2]*f[j][i][2]+M[k][3]*f[j][i][3]+M[k][4]*f[j][i][4]+M[k][5]*f[j][i][5]+M[k][6]*f[j][i][6]+M[k][7]*f[j][i][7]+M[k][8]*f[j][i][8];
                mfeq[k]=M[k][0]*feq[j][i][0]+M[k][1]*feq[j][i][1]+M[k][2]*feq[j][i][2]+M[k][3]*feq[j][i][3]+M[k][4]*feq[j][i][4]+M[k][5]*feq[j][i][5]+M[k][6]*feq[j][i][6]+M[k][7]*feq[j][i][7]+M[k][8]*feq[j][i][8];
                
                //Computando colisão:
                mfpos[k] = mf[k] - dt*Sf[k]*(mf[k] - mfeq[k]);
            }
            //Retornando para o espaço das funções:
            for (int k=0;k<=8;k++){
                fpos[j][i][k]=Minv[k][0]*mfpos[0]+Minv[k][1]*mfpos[1]+Minv[k][2]*mfpos[2]+Minv[k][3]*mfpos[3]+Minv[k][4]*mfpos[4]+Minv[k][5]*mfpos[5]+Minv[k][6]*mfpos[6]+Minv[k][7]*mfpos[7]+Minv[k][8]*mfpos[8];
            }
        }

        //Propagação:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++) for(int k=0; k<9; k++){
            int jprox = j + cy[k];
            int iprox = i + cx[k];
            if (iprox>=0 && iprox<=nx && jprox>=0 && jprox<=ny){
                    f[jprox][iprox][k] = fpos[j][i][k];
                } 
        }
         
    
          
        for (int j=0;j<=ny;j++){
            //Contorno lado esquerdo:
            //Entrada Fluido (Bounce-Back - Velocidade Imposta): 
                f[j][0][1] = fpos[j][0][3] - 2*w[3]*rho_f*(cx_dim[3]*u_in)/cs2_dim;
                f[j][0][8] = fpos[j][0][6] - 2*w[6]*rho_f*(cx_dim[6]*u_in)/cs2_dim;
                f[j][0][5] = fpos[j][0][7] - 2*w[7]*rho_f*(cx_dim[7]*u_in)/cs2_dim;

            //Contornos lado direito:
                double Uout = ux[j][nx] + 0.5*(ux[j][nx] - ux[j][nx-1]);
                double Vout = uy[j][nx] + 0.5*(uy[j][nx] - uy[j][nx-1]);
                f[j][nx][3] = - fpos[j][nx][1] + 2*w[1]*rho_f*(1+pow((cx_dim[1]*Uout+cy_dim[1]*Vout),2)/(2*cs2_dim*cs2_dim)-(Uout*Uout+Vout*Vout)/(2*cs2_dim));
                f[j][nx][7] = - fpos[j][nx][5] + 2*w[5]*rho_f*(1+pow((cx_dim[5]*Uout+cy_dim[5]*Vout),2)/(2*cs2_dim*cs2_dim)-(Uout*Uout+Vout*Vout)/(2*cs2_dim));
                f[j][nx][6] = - fpos[j][nx][8] + 2*w[8]*rho_f*(1+pow((cx_dim[8]*Uout+cy_dim[8]*Vout),2)/(2*cs2_dim*cs2_dim)-(Uout*Uout+Vout*Vout)/(2*cs2_dim));
            
        }
        
        //Contornos base e topo:
        for (int i=0;i<=nx;i++){
            //Parede inferior(rígida - bounce back):
            f[0][i][2] = fpos[0][i][4];
            f[0][i][5] = fpos[0][i][7];
            f[0][i][6] = fpos[0][i][8];

            //Parede superior(rígida - bounce back):
            f[ny][i][4] = fpos[ny][i][2];
            f[ny][i][7] = fpos[ny][i][5];
            f[ny][i][8] = fpos[ny][i][6];
        }

        //Quantidades macroscópicas:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++){ 

                rho[j][i] = f[j][i][0] + f[j][i][1] + f[j][i][2] + f[j][i][3] + f[j][i][4] + f[j][i][5] + f[j][i][6] + f[j][i][7] + f[j][i][8];
                ux[j][i] = (cx_dim[0]*f[j][i][0] + cx_dim[1]*f[j][i][1] + cx_dim[2]*f[j][i][2] + cx_dim[3]*f[j][i][3] + cx_dim[4]*f[j][i][4] + cx_dim[5]*f[j][i][5] + cx_dim[6]*f[j][i][6] + cx_dim[7]*f[j][i][7] + cx_dim[8]*f[j][i][8])/rho[j][i];
                uy[j][i] = (cy_dim[0]*f[j][i][0] + cy_dim[1]*f[j][i][1] + cy_dim[2]*f[j][i][2] + cy_dim[3]*f[j][i][3] + cy_dim[4]*f[j][i][4] + cy_dim[5]*f[j][i][5] + cy_dim[6]*f[j][i][6] + cy_dim[7]*f[j][i][7] + cy_dim[8]*f[j][i][8])/rho[j][i];
                vel[j][i] = sqrt(ux[j][i]*ux[j][i] + uy[j][i]*uy[j][i]);
        }
        
        //-----------------------------------------------------------------------------------------------------------------------------------------
        //Energia:
        //-----------------------------------------------------------------------------------------------------------------------------------------
        //Colisão MRT para energia:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++) 
        {
            double u_u = ux[j][i]*ux[j][i] + uy[j][i]*uy[j][i];
            double sum_1x = 0;
            double sum_1y = 0;
            double sum_2x = 0;
            double sum_2y = 0;
            
            for(int k=0; k<9; k++)
            {

                //Função distribuição de equilíbrio:
                double u_c = ux[j][i]*cx_dim[k] + uy[j][i]*cy_dim[k];
                geq[j][i][k] = T[j][i]*w[k]*(1 + u_c/cs2_dim + (u_c*u_c)/(2*cs2_dim*cs2_dim) - u_u/(2*cs2_dim)); // Função de Equilibrio
                //geq[j][i][k] = T[j][i]*w[k]*(1 + u_c/cs2_dim); // Função de Equilibrio

                if (k>0){
                    int jprox = j + cy[k];
                    int iprox = i + cx[k];

                    if (iprox < 0) iprox = 0;
                    if (iprox > nx) iprox = nx;
                    
                    if (jprox < 0) jprox = 0;
                    if (jprox > ny) jprox = ny;
                
                    sum_1x=sum_1x+rhot[j][i]*cp_f[j][i]*(1-dt/(2*tauT[j][i]))*(g[j][i][k]-geq[j][i][k])*cx_dim[k];
                    sum_1y=sum_1y+rhot[j][i]*cp_f[j][i]*(1-dt/(2*tauT[j][i]))*(g[j][i][k]-geq[j][i][k])*cy_dim[k];
                    sum_2x = sum_2x + w[k]*cx_dim[k]*Sigma[jprox][iprox]/(cs2_dim*dt);
                    sum_2y = sum_2y + w[k]*cy_dim[k]*Sigma[jprox][iprox]/(cs2_dim*dt);
                }

            }
            Q[j][i]=(sum_1x*sum_2x+sum_1y*sum_2y);
            
            // Colisão BGK 
            /*for(int k=0; k<9; k++){
                double Sgi = (1 - 0.5*(dt/tauT[j][i]))*Q[j][i]*w[k];
                double u_c = ux[j][i]*cx_dim[k] + uy[j][i]*cy_dim[k];
                gpos[j][i][k] = g[j][i][k] + (dt/tauT[j][i])*(geq[j][i][k] - g[j][i][k]) + dt*Sgi;  
            }*/

            //Colisão MRT:
            Sg[3] = 1.0/tauT[j][i];
            Sg[5] = 1.0/tauT[j][i];

            //Passando para espaço dos momentos e computando colisão:
            double m[9],meq[9],mpos[9],mQ[9];
            for (int k=0;k<=8;k++){
                //Passando para espaço dos momentos:
                m[k]=M[k][0]*g[j][i][0]+M[k][1]*g[j][i][1]+M[k][2]*g[j][i][2]+M[k][3]*g[j][i][3]+M[k][4]*g[j][i][4]+M[k][5]*g[j][i][5]+M[k][6]*g[j][i][6]+M[k][7]*g[j][i][7]+M[k][8]*g[j][i][8];
                meq[k]=M[k][0]*geq[j][i][0]+M[k][1]*geq[j][i][1]+M[k][2]*geq[j][i][2]+M[k][3]*geq[j][i][3]+M[k][4]*geq[j][i][4]+M[k][5]*geq[j][i][5]+M[k][6]*geq[j][i][6]+M[k][7]*geq[j][i][7]+M[k][8]*geq[j][i][8];
                mQ[k]=M[k][0]*Q[j][i]+M[k][1]*Q[j][i]+M[k][2]*Q[j][i]+M[k][3]*Q[j][i]+M[k][4]*Q[j][i]+M[k][5]*Q[j][i]+M[k][6]*Q[j][i]+M[k][7]*Q[j][i]+M[k][8]*Q[j][i];
                mQ[k] = mQ[k]*w[k];
                
                //Computando colisão:
                mpos[k] = m[k] - dt*Sg[k]*(m[k] - meq[k]) + dt*(1.0 - 0.5*dt*Sg[k])*mQ[k];
            }
            for (int k=0;k<=8;k++){
                //Retornando para o espaço das funções:
                gpos[j][i][k]=Minv[k][0]*mpos[0]+Minv[k][1]*mpos[1]+Minv[k][2]*mpos[2]+Minv[k][3]*mpos[3]+Minv[k][4]*mpos[4]+Minv[k][5]*mpos[5]+Minv[k][6]*mpos[6]+Minv[k][7]*mpos[7]+Minv[k][8]*mpos[8];
            }
        }

        //Propagação:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++) for(int k=0; k<9; k++){
            int jprox = j + cy[k];
            int iprox = i + cx[k];
            if (iprox >= 0 && iprox <= nx && jprox >= 0 && jprox <= ny){
                g[jprox][iprox][k] = gpos[j][i][k];
            }
        }

 
        for(int j=0; j<=ny; j++){
            //Entrada Fluido 1 (Anti Bounce-Back - Temperatura Imposta):
                g[j][0][1] = 2*w[3]*T_in*(1 + ((cx_dim[3]*u_in)*(cx_dim[3]*u_in))/(2*cs2_dim*cs2_dim) - (u_in*u_in)/(2*cs2_dim)) - gpos[j][0][3];
                g[j][0][8] = 2*w[6]*T_in*(1 + ((cx_dim[6]*u_in)*(cx_dim[6]*u_in))/(2*cs2_dim*cs2_dim) - (u_in*u_in)/(2*cs2_dim)) - gpos[j][0][6];
                g[j][0][5] = 2*w[7]*T_in*(1 + ((cx_dim[7]*u_in)*(cx_dim[7]*u_in))/(2*cs2_dim*cs2_dim) - (u_in*u_in)/(2*cs2_dim)) - gpos[j][0][7];
            //Saida Fluido 1 (Condição de Extrapolação):
                g[j][nx][3] = g[j][nx-1][3];
                g[j][nx][6] = g[j][nx-1][6];
                g[j][nx][7] = g[j][nx-1][7];
        }

        for (int i = 0; i <= nx; i++) {
            // --- Parede inferior (y = 0): fluxo constante ---
            g[0][i][2] = gpos[0][i][4] + (4.0/6.0)*(dt/dx)*(q/(rhot[0][i]*cp_f[0][i]));
            g[0][i][5] = gpos[0][i][7] + (1.0/6.0)*(dt/dx)*(q/(rhot[0][i]*cp_f[0][i]));
            g[0][i][6] = gpos[0][i][8] + (1.0/6.0)*(dt/dx)*(q/(rhot[0][i]*cp_f[0][i]));

            // --- Parede superior (y = ny): fluxo constante ---
            g[ny][i][4] = gpos[ny][i][2] + (4.0/6.0)*(dt/dx)*( q / (rhot[ny][i]*cp_f[ny][i]));
            g[ny][i][7] = gpos[ny][i][5] + (1.0/6.0)*(dt/dx)*( q / (rhot[ny][i]*cp_f[ny][i]));
            g[ny][i][8] = gpos[ny][i][6] + (1.0/6.0)*(dt/dx)*( q / (rhot[ny][i]*cp_f[ny][i]));
        }
        
        //Cálculo das quantidades macroscópicas e propriedades locais:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++){
            T[j][i] = (g[j][i][0] + g[j][i][1] + g[j][i][2] + g[j][i][3] + g[j][i][4] + g[j][i][5] + g[j][i][6] + g[j][i][7] + g[j][i][8])+Q[j][i]*dt/2;
        }

        //-----------------------------------------------------------------------------------------------------------------------------------------
        //Controle da simulação:
        //-----------------------------------------------------------------------------------------------------------------------------------------
        if(time%Nwri==0){
            //Printando avanço no prompt:
            printf("\n  T_mid = %.3f \n",T[(ny+1)/2][(nx+1)/2]);   

            //Calculando erro de regime permanente:
            double e = 0;
            double e_max = 0;
            for (int j=0;j<=ny;j++){
                for (int i=0;i<=nx;i++){
                    e = fabs(T_old[j][i] - T[j][i]);
                    if (e>e_max){
                        e_max = e;
                    }
                    T_old[j][i] = T[j][i];
                }
            }
            erro = e_max;

            //Montando .csv de output:
            printf("tstep = %d | erro = %.8f \n",time,erro);
            printf("tempo= %.8f \n",dt*time);
            strcpy(nome_arquivo,principal);
            sprintf(text, "%d", time);   
            strcat(nome_arquivo, text);
            strcat(nome_arquivo, ".csv");
            resolucao = fopen(nome_arquivo,"w");
            nome_arquivo[0] = '\0';
            fprintf(resolucao, "x, y, z, ux,uy,vel,T,rho,TauT,Tau_f,cp_f,rho*cp\n");
            for (int j=0;j<=ny;j++){
                for (int i=0;i<=nx;i++){
                    fprintf(resolucao, "%.12f, %.12f, %d, %.12f,%.12f,%.12f,%.12f,%.12f,%.5f,%.5f,%.5f,%.5f\n",x[i],y[j],0,ux[j][i],uy[j][i],vel[j][i],T[j][i],rho[j][i],tauT[j][i]/dt,tau_f[j][i]/dt,cp_f[j][i],cp_f[j][i]*rho[j][i]);
                }
            }
            fclose(resolucao);
        } 
    
    }
    //Fim da simulação:
    printf("\n ok");
}
//=================================================================================================================================================