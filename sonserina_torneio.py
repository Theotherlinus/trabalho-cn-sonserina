# -*- coding: utf-8 -*-
"""Torneio Tribruxo - Sonserina (Desafios 3 e 8).
Implementacao didatica com Euler, RK4, trapezios e Simpson.
"""

import os
import numpy as np
import matplotlib.pyplot as plt


# ------------------------------------------------------------
# Metodo de Euler para y' = f(t, y)
# ------------------------------------------------------------
def euler(f, t0, y0, tf, h):
    n = int(round((tf - t0) / h))
    t = np.linspace(t0, tf, n + 1)
    y = np.zeros(n + 1)
    y[0] = y0

    h_real = (tf - t0) / n
    for i in range(n):
        y[i + 1] = y[i] + h_real * f(t[i], y[i])
    return t, y


# ------------------------------------------------------------
# Metodo de Runge-Kutta de quarta ordem
# ------------------------------------------------------------
def rk4(f, t0, y0, tf, h):
    n = int(round((tf - t0) / h))
    t = np.linspace(t0, tf, n + 1)
    y = np.zeros(n + 1)
    y[0] = y0

    h_real = (tf - t0) / n
    for i in range(n):
        k1 = f(t[i], y[i])
        k2 = f(t[i] + h_real / 2.0, y[i] + h_real * k1 / 2.0)
        k3 = f(t[i] + h_real / 2.0, y[i] + h_real * k2 / 2.0)
        k4 = f(t[i] + h_real, y[i] + h_real * k3)
        y[i + 1] = y[i] + (h_real / 6.0) * (k1 + 2*k2 + 2*k3 + k4)
    return t, y


# Estimativa do tempo de atingimento por interpolacao linear entre os pontos
# da tabela obtida pelo metodo numerico.
def tempo_de_atingimento(t, y, alvo):
    for i in range(1, len(t)):
        if y[i] >= alvo:
            if y[i] == y[i - 1]:
                return t[i]
            fracao = (alvo - y[i - 1]) / (y[i] - y[i - 1])
            return t[i - 1] + fracao * (t[i] - t[i - 1])
    return None


# ------------------------------------------------------------
# Regras de integracao
# ------------------------------------------------------------
def trapezio(f, a, b, n):
    if n < 1:
        raise ValueError("n deve ser pelo menos 1")
    h = (b - a) / n
    x = np.linspace(a, b, n + 1)
    soma_interna = 0.0
    for i in range(1, n):
        soma_interna += f(x[i])
    return (h / 2.0) * (f(x[0]) + 2.0 * soma_interna + f(x[n]))


def simpson(f, a, b, n):
    if n < 2:
        raise ValueError("n deve ser pelo menos 2")
    if n % 2 != 0:
        n = n + 1
    h = (b - a) / n
    x = np.linspace(a, b, n + 1)
    soma_impar = 0.0
    soma_par = 0.0
    for i in range(1, n):
        if i % 2 == 1:
            soma_impar += f(x[i])
        else:
            soma_par += f(x[i])
    return (h / 3.0) * (f(x[0]) + 4.0 * soma_impar + 2.0 * soma_par + f(x[n]))


def erro_relativo(valor, referencia):
    if referencia == 0:
        return 0.0
    return abs(valor - referencia) / abs(referencia) * 100.0


def tabelar_edo(t, euler_y, rk4_y, intervalo, nome):
    indices = np.unique(np.linspace(0, len(t) - 1, intervalo, dtype=int))
    print("\nTabela selecionada - " + nome)
    print("  Tempo       Euler          RK4")
    for i in indices:
        print("{:7.1f} {:14.6f} {:14.6f}".format(t[i], euler_y[i], rk4_y[i]))


def principal():
    pasta_saida = os.path.dirname(os.path.abspath(__file__))

    # DESAFIO 3: dP/dt = rP(1-P/K)
    r = 0.8
    K = 1000.0
    P0 = 50.0

    def f_logistica(t, P):
        return r * P * (1.0 - P / K)

    def solucao_logistica(t):
        return K / (1.0 + (K / P0 - 1.0) * np.exp(-r * t))

    h = 0.1
    t_e, P_e = euler(f_logistica, 0.0, P0, 20.0, h)
    t_r, P_r = rk4(f_logistica, 0.0, P0, 20.0, h)
    P_exata = solucao_logistica(t_r)

    alvo = 0.90 * K
    tempo_e = tempo_de_atingimento(t_e, P_e, alvo)
    tempo_r = tempo_de_atingimento(t_r, P_r, alvo)
    tempo_exato = np.log((K / alvo - 1.0) / (K / P0 - 1.0)) / (-r)

    print("=" * 72)
    print("SONSERINA - DESAFIO 3: EXPANSÃO DAS PLANTAS MÁGICAS")
    print("=" * 72)
    print("Parâmetros: r = {:.1f} dia^-1, K = {:.0f}, P(0) = {:.0f}".format(r, K, P0))
    print("Passo h = {:.2f} dia".format(h))
    print("Tempo Euler para 90% de K: {:.6f} dias".format(tempo_e))
    print("Tempo RK4 para 90% de K:   {:.6f} dias".format(tempo_r))
    print("Tempo exato:               {:.6f} dias".format(tempo_exato))
    tabelar_edo(t_r, P_e, P_r, 9, "População das plantas")

    plt.figure(figsize=(9, 6))
    plt.plot(t_e, P_e, "o", markevery=20, markersize=3, label="Euler", alpha=0.7)
    plt.plot(t_r, P_r, "-", linewidth=2.2, label="RK4")
    plt.plot(t_r, P_exata, "--", linewidth=1.5, label="Solucao analitica")
    plt.axhline(alvo, color="darkgreen", linestyle=":", label="90% da capacidade")
    plt.xlabel("Tempo (dias)")
    plt.ylabel("População (plantas)")
    plt.title("Sonserina: expansão das plantas mágicas")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    arquivo_logistica = os.path.join(pasta_saida, "sonserina_plantas.png")
    plt.savefig(arquivo_logistica, dpi=180)

    # DESAFIO 8: Lago Negro
    def lago(x):
        return 20.0 + 5.0*np.sin(0.3*x) + 2.0*np.cos(0.6*x)

    h_valores = [10, 5, 2, 1, 0.5]
    print("\n" + "=" * 72)
    print("SONSERINA - DESAFIO 8: ÁREA ENCANTADA DO LAGO NEGRO")
    print("=" * 72)

    resultados = []
    for h_i in h_valores:
        n = int(round(100.0 / h_i))
        if n % 2 != 0:
            n += 1
        trap = trapezio(lago, 0.0, 100.0, n)
        simp = simpson(lago, 0.0, 100.0, n)
        resultados.append((h_i, n, trap, simp))
        print("h={:<4.1f} n={:<4d}  Trapezio={:.8f}  Simpson={:.8f}".format(h_i, n, trap, simp))

    # Solucao exata da integral desta funcao
    area_exata = (20.0*100.0
                   + (5.0/0.3)*(1.0 - np.cos(0.3*100.0))
                   + (2.0/0.6)*np.sin(0.6*100.0))

    trap_ref = trapezio(lago, 0.0, 100.0, 1000)
    simp_ref = simpson(lago, 0.0, 100.0, 1000)
    print("Area exata: {:.8f} m^2".format(area_exata))
    print("Trapezio (ref. fina): {:.8f} m^2 | erro relativo {:.6f}%".format(trap_ref, erro_relativo(trap_ref, area_exata)))
    print("Simpson (ref. fina):  {:.8f} m^2 | erro relativo {:.6f}%".format(simp_ref, erro_relativo(simp_ref, area_exata)))

    x_plot = np.linspace(0.0, 100.0, 1000)
    y_plot = lago(x_plot)
    plt.figure(figsize=(9, 6))
    plt.plot(x_plot, y_plot, "darkgreen", linewidth=2.2, label="Perfil encantado f(x)")
    plt.fill_between(x_plot, 0.0, y_plot, color="green", alpha=0.18)
    plt.xlabel("Distância x (m)")
    plt.ylabel("Altura f(x) (m)")
    plt.title("Sonserina: região do Lago Negro")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    arquivo_lago = os.path.join(pasta_saida, "sonserina_lago.png")
    plt.savefig(arquivo_lago, dpi=180)

    # Grafico de convergencia
    hs = np.array([item[0] for item in resultados])
    trap_vals = np.array([item[2] for item in resultados])
    simp_vals = np.array([item[3] for item in resultados])
    plt.figure(figsize=(9, 6))
    plt.plot(hs, trap_vals, "o-", label="Trapezios")
    plt.plot(hs, simp_vals, "s-", label="Simpson")
    plt.axhline(area_exata, color="darkred", linestyle="--", label="Solucao exata")
    plt.gca().invert_xaxis()
    plt.xlabel("Passo h (m)")
    plt.ylabel("Área aproximada (m²)")
    plt.title("Convergência das integrais")
    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    arquivo_convergencia = os.path.join(pasta_saida, "sonserina_convergencia.png")
    plt.savefig(arquivo_convergencia, dpi=180)

    plt.close("all")
    print("\nArquivos gerados:")
    print("-", arquivo_logistica)
    print("-", arquivo_lago)
    print("-", arquivo_convergencia)


if __name__ == "__main__":
    principal()
