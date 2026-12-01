# -*- coding: utf-8 -*-
"""Torneio Tribruxo - Sonserina (Desafios 3 e 8).
Implementacao didatica com Euler, RK4, trapezios e Simpson.
"""

import os
import matplotlib

matplotlib.use("Agg")

import numpy as np
import matplotlib.pyplot as plt


def _numero_passos(t0, tf, h):
    if h <= 0 or tf <= t0:
        raise ValueError("h deve ser positivo e tf deve ser maior que t0")
    n = int(round((tf - t0) / h))
    if n < 1:
        raise ValueError("o intervalo deve conter pelo menos um passo")
    return n


# ------------------------------------------------------------
# Metodo de Euler para y' = f(t, y)
# ------------------------------------------------------------
def euler(f, t0, y0, tf, h):
    n = _numero_passos(t0, tf, h)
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
    n = _numero_passos(t0, tf, h)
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
    if int(n) != n or n < 1:
        raise ValueError("n deve ser um inteiro positivo")
    h = (b - a) / n
    x = np.linspace(a, b, n + 1)
    soma_interna = 0.0
    for i in range(1, n):
        soma_interna += f(x[i])
    return (h / 2.0) * (f(x[0]) + 2.0 * soma_interna + f(x[n]))


def simpson(f, a, b, n):
    if int(n) != n or n < 2 or n % 2 != 0:
        raise ValueError("n deve ser um inteiro par maior ou igual a 2")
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
        raise ValueError("a referência deve ser diferente de zero")
    return abs(valor - referencia) / abs(referencia) * 100.0


def tabelar_edo(t, euler_y, rk4_y, exata, intervalo, nome):
    indices = np.unique(np.linspace(0, len(t) - 1, intervalo, dtype=int))
    print("\nTabela selecionada - " + nome)
    print("  Tempo       Euler          RK4          Referencia    Erro Euler   Erro RK4")
    for i in indices:
        print("{:7.1f} {:14.6f} {:14.6f} {:14.6f} {:12.6f} {:10.6f}".format(
            t[i], euler_y[i], rk4_y[i], exata[i],
            abs(euler_y[i] - exata[i]), abs(rk4_y[i] - exata[i])))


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

    h = 0.5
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
    tabelar_edo(t_r, P_e, P_r, P_exata, 11, "População das plantas")

    print("\nComparacao de passos para o Desafio 3")
    print("h       t90 Euler   t90 RK4     Erro max. Euler   Erro max. RK4")
    for h_i in [1.0, 0.5, 0.25, 0.1, 0.01]:
        t_i, P_e_i = euler(f_logistica, 0.0, P0, 20.0, h_i)
        _, P_r_i = rk4(f_logistica, 0.0, P0, 20.0, h_i)
        P_exata_i = solucao_logistica(t_i)
        print("{:<5.2f} {:11.4f} {:10.4f} {:16.6f} {:15.9f}".format(
            h_i,
            tempo_de_atingimento(t_i, P_e_i, alvo),
            tempo_de_atingimento(t_i, P_r_i, alvo),
            np.max(np.abs(P_e_i - P_exata_i)),
            np.max(np.abs(P_r_i - P_exata_i))))

    plt.figure(figsize=(9, 6))
    plt.plot(t_e, P_e, "o-", markevery=4, markersize=3, label="Euler", alpha=0.7)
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

    n_valores = [10, 20, 50, 100, 200, 1000]
    print("\n" + "=" * 72)
    print("SONSERINA - DESAFIO 8: ÁREA ENCANTADA DO LAGO NEGRO")
    print("=" * 72)

    resultados = []
    for n in n_valores:
        h_i = 100.0 / n
        trap = trapezio(lago, 0.0, 100.0, n)
        simp = simpson(lago, 0.0, 100.0, n)
        resultados.append((h_i, n, trap, simp))

    # Solucao exata da integral desta funcao
    area_exata = (20.0*100.0
                   + (5.0/0.3)*(1.0 - np.cos(0.3*100.0))
                   + (2.0/0.6)*np.sin(0.6*100.0))

    print("Area exata: {:.8f} m^2".format(area_exata))
    print("n      h (m)   Trapezios (m^2)  Erro T       Simpson (m^2)   Erro S")
    for h_i, n, trap, simp in resultados:
        print("{:<6d} {:<7.3f} {:<16.8f} {:<12.8f} {:<16.8f} {:.8f}".format(
            n, h_i, trap, abs(trap - area_exata), simp, abs(simp - area_exata)))
    print("Erro relativo para h=0,1 m: trapezios={:.8f}% | Simpson={:.8f}%".format(
        erro_relativo(resultados[-1][2], area_exata),
        erro_relativo(resultados[-1][3], area_exata)))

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
    trap_errors = np.array([abs(item[2] - area_exata) for item in resultados])
    simp_errors = np.array([abs(item[3] - area_exata) for item in resultados])
    plt.figure(figsize=(9, 6))
    plt.loglog(hs, trap_errors, "o-", label="Trapezios")
    plt.loglog(hs, simp_errors, "s-", label="Simpson")
    plt.gca().invert_xaxis()
    plt.xlabel("Passo h (m)")
    plt.ylabel("Erro absoluto (m²)")
    plt.title("Convergencia dos erros de integracao")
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
