//=================================================================================================================================================
// CANAL ESCOAMENTO SUBCRÍTICO DESENVOLVIDO POR JUAN
// O código foi desenvolvido tomando como base o código TC_placas_prop_var_Julia.c,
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
#define L 0.1    // [m] Comprimento total do trocador de calor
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
    double q = 50000.0;//W/m2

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
        //Colisão:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++){ 
            double u_u = ux[j][i]*ux[j][i] + uy[j][i]*uy[j][i];
                for(int k=0; k<9; k++){
                    double u_c = ux[j][i]*cx_dim[k] + uy[j][i]*cy_dim[k];
                    feq[j][i][k] = rho[j][i]*w[k]*(1 + u_c/cs2_dim + (u_c*u_c)/(2*cs2_dim*cs2_dim) - u_u/(2*cs2_dim)); // Função de Equilibrio
                    fpos[j][i][k] = f[j][i][k] + (dt/tau_f[j][i])*(feq[j][i][k] - f[j][i][k]); // Função de Distribuição pós-colisão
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
        //Colisão:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++){
            //Termo fonte para conjugado:
            double sum_1x = 0.0;
            double sum_1y = 0.0;
            double sum_2x = 0.0;
            double sum_2y = 0.0;
            for(int k=0; k<9; k++){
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
            Q[j][i]=(sum_1x*sum_2x+sum_1y*sum_2y);
             
            //Função de distribuição de equilíbrio e colisão:
            double u_u = ux[j][i]*ux[j][i] + uy[j][i]*uy[j][i];
            for(int k=0; k<9; k++){
                double S = (1 - 0.5*(dt/tauT[j][i]))*Q[j][i]*w[k];
                double u_c = ux[j][i]*cx_dim[k] + uy[j][i]*cy_dim[k];
                geq[j][i][k] =T[j][i]*w[k]*(1 + u_c/cs2_dim + (u_c*u_c)/(2*cs2_dim*cs2_dim) - u_u/(2*cs2_dim)); // Função de Equilibrio
                gpos[j][i][k] = g[j][i][k] + (dt/tauT[j][i])*(geq[j][i][k] - g[j][i][k]) + dt*S;  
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

        //Polinômios para considerar variação local das propriedades com a temperatura:
        double poly_cp[7]={2.18191520e-09, -4.30001678e-06, 3.52556641e-03, -1.53912418e+00, 3.77302377e+02, -4.92407108e+04, 2.67687191e+06};
        double poly_k[7]= {3.57960407e-15, -1.15729607e-11, 1.35477003e-08, -7.82475601e-06, 2.40633547e-03, -3.76099500e-01, 2.39023231e+01};
      
        //Cálculo das quantidades macroscópicas e propriedades locais:
        for(int j=0; j<=ny; j++) for(int i=0; i<=nx; i++){
            T[j][i] = (g[j][i][0] + g[j][i][1] + g[j][i][2] + g[j][i][3] + g[j][i][4] + g[j][i][5] + g[j][i][6] + g[j][i][7] + g[j][i][8])+Q[j][i]*dt/2;
                cp_f[j][i] =poly_cp[6]+poly_cp[5]*T[j][i]+poly_cp[4]*pow(T[j][i],2)+poly_cp[3]*pow(T[j][i],3)+poly_cp[2]*pow(T[j][i],4)+poly_cp[1]*pow(T[j][i],5)+poly_cp[0]*pow(T[j][i],6);
                K_f[j][i] =poly_k[6]+poly_k[5]*T[j][i]+poly_k[4]*pow(T[j][i],2)+poly_k[3]*pow(T[j][i],3)+poly_k[2]*pow(T[j][i],4)+poly_k[1]*pow(T[j][i],5)+poly_k[0]*pow(T[j][i],6);
                alpha_f[j][i]=K_f[j][i]/(rhot[j][i]*cp_f[j][i]);
                rhot[j][i]=12594.2-241.474*T[j][i]+2.03843*pow(T[j][i],2)-0.00899532*pow(T[j][i],3)+0.000022016*pow(T[j][i],4)-2.84633e-08*pow(T[j][i],5)+1.52204e-11*pow(T[j][i],6);
                tauT[j][i]= alpha_f[j][i]/cs2_dim + 0.5*dt;
                Sigma[j][i] = 1/(rhot[j][i]*cp_f[j][i]); 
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
            fprintf(resolucao, "x, y, z, ux,uy,vel,T,rho,TauT,Tau_f,cp_f,rho*cp,Q\n");
            for (int j=0;j<=ny;j++){
                for (int i=0;i<=nx;i++){
                    fprintf(resolucao, "%.12f, %.12f, %d, %.12f,%.12f,%.12f,%.12f,%.12f,%.5f,%.5f,%.5f,%.5f,%.5f\n",x[i],y[j],0,ux[j][i],uy[j][i],vel[j][i],T[j][i],rho[j][i],tauT[j][i]/dt,tau_f[j][i]/dt,cp_f[j][i],cp_f[j][i]*rho[j][i],Q[j][i]);
                }
            }
            fclose(resolucao);
        } 
    
    }
    //Fim da simulação:
    printf("\n ok");
}
//=================================================================================================================================================