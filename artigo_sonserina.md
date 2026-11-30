# Torneio Tribruxo: Soluções Numéricas da Casa Sonserina

**Desafios 3 e 8 — Métodos Numéricos**

## 1. Introdução e contextualização

A Sonserina recebeu a missão de estimar o crescimento de uma espécie de planta mágica e a área encantada do Lago Negro. Os problemas foram resolvidos com métodos numéricos, permitindo interpretar a evolução temporal e a convergência das aproximações integrais.

## 2. Desafio 3 — Expansão das plantas mágicas

### Modelo

$$\frac{dP}{dt}=rP\left(1-\frac P K\right), \qquad P(0)=50$$

Dados: $r=0,8$ dia$^{-1}$, $K=1000$ plantas e $0\leq t\leq20$ dias.

### Métodos

Foi aplicado o método de Euler:

$$P_{n+1}=P_n+h rP_n\left(1-\frac{P_n}{K}\right).$$

Também foi aplicado RK4:

$$P_{n+1}=P_n+\frac h6(k_1+2k_2+2k_3+k_4),$$

com $k_1,k_2,k_3,k_4$ avaliados pela função logística. Usou-se $h=0,1$ dia.

### Resultados

A população ultrapassou 90% da capacidade, isto é, 900 plantas, em:

- Euler: 6,459804 dias;
- RK4: 6,427717 dias;
- solução analítica: 6,427079 dias.

| Tempo (dias) | Euler | RK4 |
|---:|---:|---:|
| 0 | 50,000000 | 50,000000 |
| 2,5 | 268,762430 | 280,004496 |
| 5,0 | 730,790148 | 741,841260 |
| 7,5 | 955,214639 | 955,021972 |
| 10,0 | 994,182915 | 993,666569 |
| 12,5 | 999,272536 | 999,138143 |
| 15,0 | 999,909467 | 999,883273 |
| 17,5 | 999,988740 | 999,984201 |
| 20,0 | 999,998600 | 999,997862 |

O Euler apresenta maior erro quando a curva cresce rapidamente. O RK4 acompanha a solução analítica com excelente precisão mesmo com um passo relativamente grosso.

![Crescimento das plantas mágicas](Códigos/sonserina_plantas.png)

## 3. Desafio 8 — Lago Negro

### Modelo

$$A=\int_0^{100}\left(20+5\sin(0,3x)+2\cos(0,6x)\right)dx.$$

A regra dos trapézios aproxima o integral pela soma de áreas trapezoidais. A regra de Simpson aproxima cada par de subintervalos por um polinômio quadrático.

### Convergência

| h (m) | n | Trapézios (m²) | Simpson (m²) |
|---:|---:|---:|---:|
| 10,0 | 10 | 2022,882638 | 2122,412933 |
| 5,0 | 20 | 2011,240030 | 2007,359160 |
| 2,0 | 50 | 2012,779295 | 2013,076308 |
| 1,0 | 100 | 2013,004562 | 2013,079651 |
| 0,5 | 200 | 2013,060966 | 2013,079767 |

O valor analítico é:

$$A=2000+\frac5{0,3}\left(1-\cos30\right)+\frac2{0,6}\sin60\approx2013,079774\ \text{m}^2.$$

Com $h=0,1$ m, os resultados refinados foram 2013,079021 m² pelo método dos trapézios e 2013,079774 m² por Simpson. Seus erros relativos foram, respectivamente, cerca de 0,000037% e 0,000000%.

![Perfil do Lago Negro](Códigos/sonserina_lago.png)

![Convergência dos métodos](Códigos/sonserina_convergencia.png)

## 4. Conclusão

A casa Sonserina concluiu que as plantas chegam à zona crítica próxima de $t=6,43$ dias. Isso permite programar o controle antes que a estufa atinja a capacidade. Para a área encantada, Simpson apresentou convergência superior e recebeu praticamente o valor exato já em malhas finas. Os trapézios também convergiram corretamente, mas exigiram subdivisões menores.

## 5. Referências

- Enunciado: **TORNEIO TRIBRUXO: MATEMÁTICA, PROGRAMAÇÃO E MAGIA EM BUSCA DE GRANDES SOLUÇÕES**.
- Códigos-base disponíveis na pasta `Códigos/`, especialmente `integracao_trapezio_e_simpson.py` e `funcoes.py`.
