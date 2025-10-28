import numpy as np
import matplotlib.pyplot as plt
import pandas as pd

def temperatura_cu(x, k_al, k_cu, T_c, T_h, L_c1, L_c2, L):
    if 0 < x <= L_c1:
        C_3 = (T_c - T_h) / (L_c1 * ((k_al / k_cu) - 1) + L_c2 * (1 - (k_al / k_steel)) + L * (k_al / k_steel))
        C_1 = (k_al / k_cu) * C_3
        C_2 = T_h
        return C_1 * x + C_2
    return None


def temperatura_al(x, k_cu, k_al, k_steel, T_c, T_h, L_c1, L_c2, L):
    if L_c1 < x <= L_c2:
        C_3 = (T_c - T_h) / (L_c1 * ((k_al / k_cu) - 1) + L_c2 * (1 - (k_al / k_steel)) + L * (k_al / k_steel))
        C_4 = ((k_al / k_cu) - 1) * C_3 * L_c1 + T_h
        return C_3 * x + C_4
    return None


def temperatura_steel(x, k_al, k_steel, T_c, T_h, L_c1, L_c2, L):
    if L_c2 < x <= L:
        C_3 = (T_c - T_h) / (L_c1 * ((k_al / k_cu) - 1) + L_c2 * (1 - (k_al / k_steel)) + L * (k_al / k_steel))
        C_5 = (k_al / k_steel) * C_3
        C_6 = T_c - (k_al / k_steel) * C_3 * L
        return C_5 * x + C_6
    return None

# Variáveis
L = 0.15        # Comprimento total [m]
L_c1 = 0.025    # Fronteira Cu-Al [m]
L_c2 = 0.10     # Fronteira Al-Aço [m]
T_h = 313.15    # Temperatura na parede esquerda [K]
T_c = 293.15    # Temperatura na parede direita [K]
k_cu = 401.2    # Condutividade térmica do cobre [W/mK]
k_al = 210      # Condutividade térmica do alumínio [W/mK]
k_steel = 50    # Condutividade térmica do aço [W/mK]

# Leitura do arquivo CSV
file_path = '/home/lbm//Documentos/IC_Juan/Códigos_Juan/Códigos/Three_Solid_Conduction_Tau_cte/Transient_Conduction1D_dt2.5e-05_test/Three_solid_nx499_step16000000.csv'  # Ajuste o caminho conforme necessário
data = pd.read_csv(file_path)

data.columns = data.columns.str.strip()
print("Colunas disponíveis no CSV:", data.columns)

# Extração de dados
x_lbm = data.iloc[:, 0].values / 1000  # Convertendo mm para m
T_lbm = data.iloc[:, -1].values

# Solução Analítica
T_an = np.array([
    temperatura_cu(x, k_al, k_cu, T_c, T_h, L_c1, L_c2, L) if x <= L_c1 else
    temperatura_al(x, k_cu, k_al, k_steel, T_c, T_h, L_c1, L_c2, L) if x <= L_c2 else
    temperatura_steel(x, k_al, k_steel, T_c, T_h, L_c1, L_c2, L) for x in x_lbm
])


# Cálculo do erro percentual
erro = 100 * np.sqrt(np.sum((T_an - T_lbm) ** 2) / np.sum(T_an ** 2))
print(f"Erro percentual: {erro:.9f}%")

# plt.style.use('dark_background')
# Plotalem dos resultados
plt.figure(figsize=(8, 5))
plt.plot(x_lbm, T_an, label='Solução Analítica', color='#f7c530ff')
plt.plot(x_lbm, T_lbm, 'bo', markersize=2, label='Resultados do CSV', markevery=10)
plt.axvline(x=L_c1, linestyle='--', color='b', label='Fronteira Cobre/Alumínio')
plt.axvline(x=L_c2, linestyle='-.', color='b', label='Fronteira Alumínio/Aço')
plt.text(0.105, 307.5, f"Erro: {erro:.9f}%", fontsize=12, color="black", bbox=dict(facecolor='white', alpha=0.5))
plt.xlabel('Posição x (m)')
plt.ylabel('Temperatura (K)')
plt.title('Distribuição de Temperatura nos Três Sólidos')
plt.legend()
plt.grid(True, 'major', color='#2f8ca3')
plt.show()