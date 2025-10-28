# Error Analysis
# Created by JPGarcia

import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

def temperatura_al(x, k_ag, k_al, T_c, T_h, L_c, L):
    if 0 < x <= L_c:
        return (k_ag / k_al) * ((T_c - T_h) / (((k_ag / k_al) - 1) * L_c + L)) * x + T_h
    return None

def temperatura_ag(x, k_ag, k_al, T_c, T_h, L_c, L):
    if L_c <= x <= L:
        fator = (T_c - T_h) / (((k_ag / k_al) - 1) * L_c + L)
        return fator * x + T_c - fator * L
    return None

# Variables
L = 0.6       # Total Length
L_c = 0.3     # Boundary between the material
T_h = 313.15  # [K] Twall on the left
T_c = 293.15  # [K] Twall on the right
k_al = 401.2    # [W/mK] Aluminium Thermal Conductivity
k_ag = 149.6    # [W/mK] Silver Thermal Conductivity

# CSV data reading
file_path = '/home/lbm/Documentos/IC_Juan/Códigos_Juan/Códigos/Two_Solid_Conduction_Original_Tau_cte/Transient_Conduction1D_dt2.5e-03_test/Two_solid_nx499_step1580000.csv'
data = pd.read_csv(file_path)

# Avoiding mistakes with columns
data.columns = data.columns.str.strip()

# Analysing Columns' Names
print("Colunas disponíveis no CSV:", data.columns)

# Exctracting Info
x_lbm = data.iloc[:, 0].values / 1000  # Converting mm to m
T_lbm = data.iloc[:, -1].values

# Analytical Solution
T_an = np.array([temperatura_al(x, k_ag, k_al, T_c, T_h, L_c, L) if x <= L_c else temperatura_ag(x, k_ag, k_al, T_c, T_h, L_c, L) for x in x_lbm])

# Calculating the Error
erro = 100 * np.sqrt(np.sum((T_an - T_lbm) ** 2) / np.sum(T_an ** 2))
print(f"Erro percentual: {erro:.9f}%")

# Plotting the results
plt.figure(figsize=(8, 5))
plt.plot(x_lbm, T_an, label='Solução Analítica', color='r')
plt.plot(x_lbm, T_lbm, 'bo', markersize=2, label='Resultados do CSV',markevery=10)
plt.axvline(x=L_c, linestyle='--', color='b', label='Fronteira Cobre/Silicone')
# Exibindo o erro no gráfico
plt.text(0.4, 308.7, f"Erro: {erro:.9f}%", fontsize=12, color="black", bbox=dict(facecolor='white', alpha=0.5))
plt.xlabel('Posição x (m)')
plt.ylabel('Temperatura (K)')
plt.title('Distribuição de Temperatura em Cobre e Silicone')
plt.legend()
plt.grid()
plt.show()
