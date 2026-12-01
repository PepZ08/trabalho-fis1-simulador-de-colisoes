"""
Simulação de colisões elásticas entre esferas ("bolas de sinuca") em 2D.

Como executar:
    python simulacao.py                      # usa os valores padrão
    python simulacao.py --n 30 --dt 0.01     # parâmetros pela linha de comando
    python simulacao.py --config config.json # parâmetros lidos de um arquivo

Teclas durante a simulação:
    ESPAÇO -> pausa / continua
    R      -> reinicia com novas posições e velocidades aleatórias
    ESC    -> sai

Dependência: pygame  (pip install pygame)
"""

import argparse
import json
import math
import random
import sys

import pygame


# =============================================================================
# 1) PARÂMETROS DO PROGRAMA
# =============================================================================
# Valores padrão. Podem ser sobrescritos por um arquivo JSON (--config) e,
# depois, pela linha de comando (a linha de comando tem prioridade).
PADRAO = {
    "n": 20,              # número de esferas
    "largura": 900,       # largura da janela (pixels)
    "altura": 600,        # altura da janela (pixels)
    "raio_min": 12.0,     # raio mínimo das esferas
    "raio_max": 28.0,     # raio máximo das esferas
    "vel_media": 150.0,   # velocidade média inicial (pixels/segundo)
    "dt": 0.005,          # intervalo de tempo da integração (segundos)
    "passos_por_quadro": 4,  # quantos passos dt são calculados a cada quadro desenhado
    "fps": 60,            # quadros por segundo da animação
    "semente": None,      # semente do gerador aleatório (None = aleatória)
}


def ler_parametros():
    """Lê os parâmetros: padrão -> arquivo JSON (opcional) -> linha de comando."""
    parser = argparse.ArgumentParser(description="Simulação de colisões entre esferas")
    parser.add_argument("--config", help="arquivo JSON com os parâmetros")
    for chave, valor in PADRAO.items():
        tipo = float if isinstance(valor, float) else int
        parser.add_argument(f"--{chave}", type=tipo, default=None)
    args = parser.parse_args()

    params = dict(PADRAO)
    if args.config:  # arquivo de input
        with open(args.config, encoding="utf-8") as f:
            params.update(json.load(f))
    for chave in PADRAO:  # linha de comando tem prioridade
        valor = getattr(args, chave)
        if valor is not None:
            params[chave] = valor
    return params


# =============================================================================
# 2) ESTADO DO SISTEMA: listas com N posições, N velocidades, raios e massas
# =============================================================================
class Sistema:
    def __init__(self, p):
        self.p = p
        self.W = p["largura"]
        self.H = p["altura"]
        self.inicializar()

    def inicializar(self):
        """Cria as N esferas com posições e velocidades aleatórias."""
        p = self.p
        n = p["n"]
        # Listas (vetores) do estado: x, y, vx, vy, raio, massa, cor
        self.x, self.y = [], []
        self.vx, self.vy = [], []
        self.r, self.m = [], []
        self.cor = []

        for i in range(n):
            raio = random.uniform(p["raio_min"], p["raio_max"])

            # Sorteia uma posição que não sobreponha nenhuma esfera já criada
            # (tenta até 1000 vezes; se a caixa estiver cheia demais, avisa).
            for _ in range(1000):
                xi = random.uniform(raio, self.W - raio)
                yi = random.uniform(raio, self.H - raio)
                livre = all(
                    (xi - self.x[j]) ** 2 + (yi - self.y[j]) ** 2 > (raio + self.r[j]) ** 2
                    for j in range(i)
                )
                if livre:
                    break
            else:
                sys.exit("Não coube! Diminua o número de esferas ou os raios.")

            # Velocidade: módulo em torno da velocidade média, direção aleatória
            modulo = random.uniform(0.5, 1.5) * p["vel_media"]
            angulo = random.uniform(0, 2 * math.pi)

            self.x.append(xi)
            self.y.append(yi)
            self.vx.append(modulo * math.cos(angulo))
            self.vy.append(modulo * math.sin(angulo))
            self.r.append(raio)
            # Massa proporcional à área do disco (densidade constante).
            # Assim bolas maiores são mais "pesadas".
            self.m.append(raio ** 2)
            self.cor.append((random.randint(60, 255), random.randint(60, 255), random.randint(60, 255)))

        self.num_colisoes = 0

    # -------------------------------------------------------------------------
    # 3) PASSO DE TEMPO
    # -------------------------------------------------------------------------
    def passo(self, dt):
        """Avança a simulação em um intervalo dt."""
        self.mover(dt)
        self.colisoes_paredes()
        self.colisoes_esferas()

    def mover(self, dt):
        """Integração de Euler (movimento retilíneo uniforme entre colisões):
        x(novo) = x(atual) + vx * dt ;  y(novo) = y(atual) + vy * dt"""
        for i in range(len(self.x)):
            self.x[i] += self.vx[i] * dt
            self.y[i] += self.vy[i] * dt

    # -------------------------------------------------------------------------
    # 4) COLISÃO COM AS PAREDES
    # -------------------------------------------------------------------------
    def colisoes_paredes(self):
        """Se a esfera passou da parede, ela é recolocada encostada na parede
        e a componente da velocidade perpendicular à parede troca de sinal
        (reflexão especular, colisão elástica com um corpo de massa infinita)."""
        for i in range(len(self.x)):
            r = self.r[i]
            if self.x[i] - r < 0:            # parede esquerda
                self.x[i] = r
                self.vx[i] = abs(self.vx[i])
            elif self.x[i] + r > self.W:     # parede direita
                self.x[i] = self.W - r
                self.vx[i] = -abs(self.vx[i])
            if self.y[i] - r < 0:            # parede de cima
                self.y[i] = r
                self.vy[i] = abs(self.vy[i])
            elif self.y[i] + r > self.H:     # parede de baixo
                self.y[i] = self.H - r
                self.vy[i] = -abs(self.vy[i])

    # -------------------------------------------------------------------------
    # 5) COLISÃO ENTRE ESFERAS
    # -------------------------------------------------------------------------
    def colisoes_esferas(self):
        """Testa todos os pares (i, j). Se a distância entre os centros for
        menor que a soma dos raios, houve colisão."""
        n = len(self.x)
        for i in range(n):
            for j in range(i + 1, n):
                dx = self.x[j] - self.x[i]
                dy = self.y[j] - self.y[i]
                dist2 = dx * dx + dy * dy
                soma_r = self.r[i] + self.r[j]
                if dist2 < soma_r * soma_r and dist2 > 0:
                    self.resolver_colisao(i, j, dx, dy, math.sqrt(dist2), soma_r)

    def resolver_colisao(self, i, j, dx, dy, dist, soma_r):
        """Colisão elástica em 2D entre as esferas i e j.

        Física:
          * A força de contato age só na direção da linha que une os centros
            (vetor normal n). Logo, só a componente da velocidade ao longo de n
            muda; a componente tangencial de cada esfera fica igual.
          * Ao longo de n o problema vira uma colisão elástica 1D, com
            conservação do momento linear e da energia cinética:
                m1 v1 + m2 v2 = m1 v1' + m2 v2'
                ½m1 v1² + ½m2 v2² = ½m1 v1'² + ½m2 v2'²
          * Resolvendo, a variação de velocidade de cada esfera é:
                v1' = v1 - (2 m2 / (m1+m2)) * [(v1 - v2)·n] n
                v2' = v2 + (2 m1 / (m1+m2)) * [(v1 - v2)·n] n
        """
        m1, m2 = self.m[i], self.m[j]

        # Vetor normal unitário (de i para j)
        nx, ny = dx / dist, dy / dist

        # --- Correção de posição ---
        # Como o tempo é discreto, as esferas já estão um pouco sobrepostas.
        # Afastamos as duas ao longo de n até ficarem apenas encostadas,
        # dividindo o deslocamento de forma inversa à massa (a mais leve anda mais).
        sobreposicao = soma_r - dist
        self.x[i] -= nx * sobreposicao * m2 / (m1 + m2)
        self.y[i] -= ny * sobreposicao * m2 / (m1 + m2)
        self.x[j] += nx * sobreposicao * m1 / (m1 + m2)
        self.y[j] += ny * sobreposicao * m1 / (m1 + m2)

        # --- Correção de velocidade ---
        # Velocidade relativa projetada na normal
        v_rel_n = (self.vx[i] - self.vx[j]) * nx + (self.vy[i] - self.vy[j]) * ny

        # Se v_rel_n <= 0 as esferas já estão se afastando: não faz nada
        # (evita que elas fiquem "grudadas" trocando velocidade várias vezes).
        if v_rel_n <= 0:
            return

        fator = 2 * v_rel_n / (m1 + m2)
        self.vx[i] -= fator * m2 * nx
        self.vy[i] -= fator * m2 * ny
        self.vx[j] += fator * m1 * nx
        self.vy[j] += fator * m1 * ny
        self.num_colisoes += 1

    # -------------------------------------------------------------------------
    # 6) GRANDEZAS CONSERVADAS (para conferir a física na tela)
    # -------------------------------------------------------------------------
    def energia_cinetica(self):
        return sum(0.5 * self.m[i] * (self.vx[i] ** 2 + self.vy[i] ** 2) for i in range(len(self.x)))


# =============================================================================
# 7) DESENHO E LAÇO PRINCIPAL
# =============================================================================
def desenhar(tela, s, fonte, pausado, E0):
    tela.fill((15, 90, 45))  # fundo verde, como uma mesa de sinuca
    for i in range(len(s.x)):
        centro = (int(s.x[i]), int(s.y[i]))
        pygame.draw.circle(tela, s.cor[i], centro, int(s.r[i]))
        pygame.draw.circle(tela, (0, 0, 0), centro, int(s.r[i]), 1)
        # Pequena linha indicando a direção da velocidade
        fim = (int(s.x[i] + s.vx[i] * 0.08), int(s.y[i] + s.vy[i] * 0.08))
        pygame.draw.line(tela, (255, 255, 255), centro, fim, 1)

    E = s.energia_cinetica()
    textos = [
        f"N = {len(s.x)}   dt = {s.p['dt']}   colisoes entre esferas = {s.num_colisoes}",
        f"Energia cinetica: {E:,.0f}  (variacao: {100 * (E - E0) / E0:+.6f} %)",
        "ESPACO pausa | R reinicia | ESC sai" + ("   [PAUSADO]" if pausado else ""),
    ]
    for k, t in enumerate(textos):
        tela.blit(fonte.render(t, True, (255, 255, 255)), (10, 10 + 20 * k))
    pygame.display.flip()


def main():
    p = ler_parametros()
    if p["semente"] is not None:
        random.seed(p["semente"])

    pygame.init()
    tela = pygame.display.set_mode((p["largura"], p["altura"]))
    pygame.display.set_caption("Simulação de colisões - bolas de sinuca")
    fonte = pygame.font.SysFont("consolas", 16)
    relogio = pygame.time.Clock()

    s = Sistema(p)
    E0 = s.energia_cinetica()  # energia inicial, para comparar
    pausado = False

    # A simulação começa imediatamente ao abrir a janela
    rodando = True
    while rodando:
        # --- Eventos do teclado / janela ---
        for ev in pygame.event.get():
            if ev.type == pygame.QUIT:
                rodando = False
            elif ev.type == pygame.KEYDOWN:
                if ev.key == pygame.K_ESCAPE:
                    rodando = False
                elif ev.key == pygame.K_SPACE:
                    pausado = not pausado
                elif ev.key == pygame.K_r:
                    s.inicializar()
                    E0 = s.energia_cinetica()

        # --- Física: vários passos dt por quadro ---
        if not pausado:
            for _ in range(p["passos_por_quadro"]):
                s.passo(p["dt"])

        # --- Desenho ---
        desenhar(tela, s, fonte, pausado, E0)
        relogio.tick(p["fps"])

    pygame.quit()


if __name__ == "__main__":
    main()
