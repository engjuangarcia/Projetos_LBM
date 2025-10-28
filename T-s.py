import matplotlib.pyplot as plt
from CoolProp.CoolProp import PropsSI
import numpy as np

# Função para calcular a curva de saturação
def calcular_curva_saturacao():
    s_liquido_saturado = []
    T_liquido_saturado = []
    s_vapor_saturado = []
    T_vapor_saturado = []

    pressures = np.linspace(1e4, 22.064e6, 100)  # de 0,01 MPa a 22,064 MPa (ponto crítico)

    for p in pressures:
        s_liq = PropsSI('S', 'P', p, 'Q', 0, 'Water')
        T_liq = PropsSI('T', 'P', p, 'Q', 0, 'Water')
        s_liquido_saturado.append(s_liq)
        T_liquido_saturado.append(T_liq)

        s_vap = PropsSI('S', 'P', p, 'Q', 1, 'Water')
        T_vap = PropsSI('T', 'P', p, 'Q', 1, 'Water')
        s_vapor_saturado.append(s_vap)
        T_vapor_saturado.append(T_vap)

    return s_liquido_saturado, T_liquido_saturado, s_vapor_saturado, T_vapor_saturado

# Função para plotar os gráficos T-s
def plotar_diagrama_ts():
    s_liquido, T_liquido, s_vapor, T_vapor = calcular_curva_saturacao()
    
    # Gráfico a) Sem regeneração
    plt.figure(figsize=(8, 6))
    plt.plot(s_liquido, T_liquido, 'k-', label='Líquido Saturado')
    plt.plot(s_vapor, T_vapor, 'k-', label='Vapor Saturado')

    # Pontos de exemplo para um ciclo sem regeneração (modifique conforme necessário)
    plt.plot([4.5, 7.5, 5.8, 1.0, 4.5], [600, 600, 300, 300, 600], 'ko-')
    plt.annotate('1', (4.5, 600))
    plt.annotate('2', (7.5, 600))
    plt.annotate('3', (5.8, 300))
    plt.annotate('4', (1.0, 300))

    plt.title("a) Sem regeneração")
    plt.xlabel('Entropia [J/kg·K]')
    plt.ylabel('Temperatura [K]')
    plt.grid(True)
    plt.legend()
    plt.show()

    # Gráfico b) Sem regeneração, com reaquecimento
    plt.figure(figsize=(8, 6))
    plt.plot(s_liquido, T_liquido, 'k-', label='Líquido Saturado')
    plt.plot(s_vapor, T_vapor, 'k-', label='Vapor Saturado')

    # Pontos de exemplo para um ciclo sem regeneração, com reaquecimento
    plt.plot([4.5, 7.5, 6.0, 5.8, 1.0, 4.5], [600, 600, 800, 300, 300, 600], 'ko-')
    plt.annotate('1', (4.5, 600))
    plt.annotate('2', (7.5, 600))
    plt.annotate('3', (6.0, 800))
    plt.annotate('4', (5.8, 300))
    plt.annotate('5', (1.0, 300))

    plt.title("b) Sem regeneração, com reaquecimento")
    plt.xlabel('Entropia [J/kg·K]')
    plt.ylabel('Temperatura [K]')
    plt.grid(True)
    plt.legend()
    plt.show()

    # Gráfico c) Sem regeneração, sem reaquecimento
    plt.figure(figsize=(8, 6))
    plt.plot(s_liquido, T_liquido, 'k-', label='Líquido Saturado')
    plt.plot(s_vapor, T_vapor, 'k-', label='Vapor Saturado')

    # Pontos de exemplo para um ciclo sem regeneração e sem reaquecimento
    plt.plot([4.5, 6.0, 1.0, 4.5], [600, 600, 300, 600], 'ko-')
    plt.annotate('1', (4.5, 600))
    plt.annotate('2', (6.0, 600))
    plt.annotate('3', (1.0, 300))

    plt.title("c) Sem regeneração, sem reaquecimento")
    plt.xlabel('Entropia [J/kg·K]')
    plt.ylabel('Temperatura [K]')
    plt.grid(True)
    plt.legend()
    plt.show()

# Chamar a função para plotar os gráficos
plotar_diagrama_ts()
