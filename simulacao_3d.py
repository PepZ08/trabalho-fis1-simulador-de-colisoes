"""
Simulação de colisões elásticas entre esferas em 3D ("bolas de sinuca" numa caixa).

A física é a mesma da versão 2D, agora com a coordenada z:
  * cada esfera tem posição (x, y, z) e velocidade (vx, vy, vz);
  * as paredes são as 6 faces de um cubo;
  * a colisão entre esferas usa o vetor normal 3D (nx, ny, nz).

O desenho 3D é feito "na mão" com pygame: cada ponto 3D é girado conforme a
câmera e projetado na tela com perspectiva (objetos longe ficam menores).
Para reforçar a sensação de profundidade: chão quadriculado, sombras no chão,
esferas sombreadas, neblina com a distância e arestas da frente por cima.
Para reforçar a sensação de colisão: as bolas piscam, aparece um anel de
impacto no ponto de contato e toca um som proporcional à força da batida.

Como executar:
    python simulacao_3d.py
    python simulacao_3d.py --n 40 --vel_media 200
    python simulacao_3d.py --config config_3d.json

Controles:
    arrastar o mouse  -> gira a câmera
    setas             -> gira a câmera
    A                 -> liga/desliga rotação automática da câmera
    S                 -> liga/desliga o som
    ESPAÇO            -> pausa / continua
    R                 -> reinicia com novas posições e velocidades aleatórias
    ESC               -> sai

Dependência: pygame (ou pygame-ce)
"""

import argparse
import array
import json
import math
import random
import sys

import pygame


# =============================================================================
# 1) PARÂMETROS DO PROGRAMA
# =============================================================================
PADRAO = {
    "n": 30,               # número de esferas
    "lado": 400.0,         # lado do cubo onde as esferas ficam (unidades da simulação)
    "largura": 1000,       # largura da janela (pixels)
    "altura": 700,         # altura da janela (pixels)
    "raio_min": 12.0,      # raio mínimo das esferas
    "raio_max": 26.0,      # raio máximo das esferas
    "vel_media": 150.0,    # velocidade média inicial (unidades/segundo)
    "dt": 0.005,           # intervalo de tempo da integração (segundos)
    "passos_por_quadro": 4,  # passos dt calculados a cada quadro desenhado
    "fps": 60,             # quadros por segundo
    "semente": None,       # semente do gerador aleatório (None = aleatória)
}


def ler_parametros():
    """Lê os parâmetros: padrão -> arquivo JSON (opcional) -> linha de comando."""
    parser = argparse.ArgumentParser(description="Simulação 3D de colisões entre esferas")
    parser.add_argument("--config", help="arquivo JSON com os parâmetros")
    for chave, valor in PADRAO.items():
        tipo = float if isinstance(valor, float) else int
        parser.add_argument(f"--{chave}", type=tipo, default=None)
    args = parser.parse_args()

    params = dict(PADRAO)
    if args.config:
        with open(args.config, encoding="utf-8") as f:
            params.update(json.load(f))
    for chave in PADRAO:
        valor = getattr(args, chave)
        if valor is not None:
            params[chave] = valor
    return params


# =============================================================================
# 2) ESTADO DO SISTEMA: N posições (x, y, z) e N velocidades (vx, vy, vz)
# =============================================================================
class Sistema:
    def __init__(self, p):
        self.p = p
        self.L = p["lado"]   # o cubo vai de 0 até L em x, y e z (y é a vertical)
        self.inicializar()

    def inicializar(self):
        """Cria as N esferas com posições e velocidades aleatórias."""
        p, L = self.p, self.L
        self.x, self.y, self.z = [], [], []
        self.vx, self.vy, self.vz = [], [], []
        self.r, self.m, self.cor = [], [], []

        for i in range(p["n"]):
            raio = random.uniform(p["raio_min"], p["raio_max"])

            # Sorteia uma posição dentro do cubo sem sobrepor outra esfera
            for _ in range(2000):
                xi = random.uniform(raio, L - raio)
                yi = random.uniform(raio, L - raio)
                zi = random.uniform(raio, L - raio)
                livre = all(
                    (xi - self.x[j]) ** 2 + (yi - self.y[j]) ** 2 + (zi - self.z[j]) ** 2
                    > (raio + self.r[j]) ** 2
                    for j in range(i)
                )
                if livre:
                    break
            else:
                sys.exit("Não coube! Diminua o número de esferas ou os raios.")

            # Direção aleatória uniforme na esfera: sorteia cos(theta) e phi
            modulo = random.uniform(0.5, 1.5) * p["vel_media"]
            cos_t = random.uniform(-1, 1)
            sen_t = math.sqrt(1 - cos_t ** 2)
            phi = random.uniform(0, 2 * math.pi)

            self.x.append(xi)
            self.y.append(yi)
            self.z.append(zi)
            self.vx.append(modulo * sen_t * math.cos(phi))
            self.vy.append(modulo * sen_t * math.sin(phi))
            self.vz.append(modulo * cos_t)
            self.r.append(raio)
            # Em 3D a massa é proporcional ao VOLUME da esfera (r³)
            self.m.append(raio ** 3)
            self.cor.append((random.randint(70, 255), random.randint(70, 255), random.randint(70, 255)))

        self.num_colisoes = 0
        # "brilho" de cada bola logo após uma colisão (0 = normal, 1 = máximo)
        self.flash = [0.0] * p["n"]
        # Lista de eventos de colisão do quadro, usada só para efeitos visuais e som:
        # (tipo, x, y, z, intensidade) com tipo "bola" ou "parede"
        self.eventos = []

    # -------------------------------------------------------------------------
    # 3) PASSO DE TEMPO
    # -------------------------------------------------------------------------
    def passo(self, dt):
        self.mover(dt)
        self.colisoes_paredes()
        self.colisoes_esferas()

    def mover(self, dt):
        """Integração de Euler: x(novo) = x(atual) + vx * dt (idem para y e z)."""
        for i in range(len(self.x)):
            self.x[i] += self.vx[i] * dt
            self.y[i] += self.vy[i] * dt
            self.z[i] += self.vz[i] * dt

    # -------------------------------------------------------------------------
    # 4) COLISÃO COM AS 6 PAREDES DO CUBO
    # -------------------------------------------------------------------------
    def colisoes_paredes(self):
        """Para cada eixo, se a esfera passou da parede, ela volta a encostar
        na parede e a componente da velocidade naquele eixo inverte de sinal."""
        L = self.L
        for i in range(len(self.x)):
            r = self.r[i]
            for pos, vel in ((self.x, self.vx), (self.y, self.vy), (self.z, self.vz)):
                if pos[i] - r < 0 or pos[i] + r > L:
                    v_antes = abs(vel[i])
                    if pos[i] - r < 0:
                        pos[i] = r
                        vel[i] = v_antes
                    else:
                        pos[i] = L - r
                        vel[i] = -v_antes
                    # registra o evento (só para o som da batida na parede)
                    self.eventos.append(("parede", self.x[i], self.y[i], self.z[i],
                                         min(1.0, v_antes / (2 * self.p["vel_media"]))))

    # -------------------------------------------------------------------------
    # 5) COLISÃO ENTRE ESFERAS
    # -------------------------------------------------------------------------
    def colisoes_esferas(self):
        """Testa todos os pares: colidiram se distância < r_i + r_j."""
        n = len(self.x)
        for i in range(n):
            for j in range(i + 1, n):
                dx = self.x[j] - self.x[i]
                dy = self.y[j] - self.y[i]
                dz = self.z[j] - self.z[i]
                dist2 = dx * dx + dy * dy + dz * dz
                soma_r = self.r[i] + self.r[j]
                if 0 < dist2 < soma_r * soma_r:
                    self.resolver_colisao(i, j, dx, dy, dz, math.sqrt(dist2), soma_r)

    def resolver_colisao(self, i, j, dx, dy, dz, dist, soma_r):
        """Colisão elástica em 3D.

        Só a componente da velocidade na direção n (linha entre os centros)
        muda. Conservando momento e energia cinética nessa direção:
            v1' = v1 - (2 m2 / (m1+m2)) * [(v1 - v2)·n] n
            v2' = v2 + (2 m1 / (m1+m2)) * [(v1 - v2)·n] n
        É exatamente a fórmula do 2D, só que os vetores têm 3 componentes.
        """
        m1, m2 = self.m[i], self.m[j]
        nx, ny, nz = dx / dist, dy / dist, dz / dist   # vetor normal unitário

        # Correção de posição: desfaz a sobreposição (a mais leve anda mais)
        sobre = soma_r - dist
        a = sobre * m2 / (m1 + m2)
        b = sobre * m1 / (m1 + m2)
        self.x[i] -= nx * a; self.y[i] -= ny * a; self.z[i] -= nz * a
        self.x[j] += nx * b; self.y[j] += ny * b; self.z[j] += nz * b

        # Velocidade relativa na direção normal
        v_rel_n = ((self.vx[i] - self.vx[j]) * nx
                   + (self.vy[i] - self.vy[j]) * ny
                   + (self.vz[i] - self.vz[j]) * nz)
        if v_rel_n <= 0:      # já estão se afastando
            return

        fator = 2 * v_rel_n / (m1 + m2)
        self.vx[i] -= fator * m2 * nx; self.vy[i] -= fator * m2 * ny; self.vz[i] -= fator * m2 * nz
        self.vx[j] += fator * m1 * nx; self.vy[j] += fator * m1 * ny; self.vz[j] += fator * m1 * nz
        self.num_colisoes += 1

        # --- Só efeitos (não muda a física) ---
        # Intensidade da batida: velocidade de aproximação comparada à média
        intensidade = min(1.0, v_rel_n / (2 * self.p["vel_media"]))
        self.flash[i] = max(self.flash[i], intensidade)
        self.flash[j] = max(self.flash[j], intensidade)
        # Ponto de contato: na superfície da esfera i, na direção de j
        ri = self.r[i]
        self.eventos.append(("bola", self.x[i] + nx * ri, self.y[i] + ny * ri,
                             self.z[i] + nz * ri, intensidade))

    def energia_cinetica(self):
        return sum(0.5 * self.m[i] * (self.vx[i] ** 2 + self.vy[i] ** 2 + self.vz[i] ** 2)
                   for i in range(len(self.x)))


# =============================================================================
# 6) CÂMERA: gira os pontos 3D e projeta na tela 2D com perspectiva
# =============================================================================
class Camera:
    def __init__(self, largura, altura, lado):
        self.cx, self.cy = largura / 2, altura / 2 + 20   # centro da tela
        self.yaw = 0.6        # rotação em torno do eixo vertical (radianos)
        self.pitch = -0.4     # inclinação: negativo = olhando de cima para baixo
        self.dist = 2.2 * lado            # distância da câmera ao centro do cubo
        self.foco = 1.1 * min(largura, altura)  # "zoom" da lente
        self.meio = lado / 2  # gira em torno do centro do cubo

    def projetar(self, x, y, z):
        """Retorna (x_tela, y_tela, profundidade, escala) de um ponto 3D."""
        # Coloca a origem no centro do cubo
        x, y, z = x - self.meio, y - self.meio, z - self.meio
        # Rotação em torno do eixo y (yaw)
        c, s = math.cos(self.yaw), math.sin(self.yaw)
        x, z = c * x + s * z, -s * x + c * z
        # Rotação em torno do eixo x (pitch)
        c, s = math.cos(self.pitch), math.sin(self.pitch)
        y, z = c * y - s * z, s * y + c * z
        # Perspectiva: divide pela profundidade -> o que está longe fica menor
        prof = z + self.dist
        escala = self.foco / prof
        return self.cx + x * escala, self.cy - y * escala, prof, escala


# =============================================================================
# 7) EFEITOS: som da batida e esferas sombreadas
# =============================================================================
class Som:
    """Gera um "toc" curto (senoide amortecida) sem precisar de arquivo de áudio."""

    def __init__(self):
        self.ativo = False
        try:
            pygame.mixer.init(frequency=44100, size=-16, channels=1)
            freq, _, canais = pygame.mixer.get_init()
            self.bola = self._criar(freq, canais, 1800, 0.045)    # batida bola-bola
            self.parede = self._criar(freq, canais, 700, 0.03)    # batida na parede
            pygame.mixer.set_num_channels(16)
            self.ativo = True
        except Exception:
            pass  # sem placa de som: a simulação roda em silêncio

    @staticmethod
    def _criar(freq, canais, hz, duracao):
        amostras = array.array("h")
        for k in range(int(freq * duracao)):
            t = k / freq
            v = int(14000 * math.exp(-t * 90) * math.sin(2 * math.pi * hz * t))
            amostras.extend([v] * canais)
        return pygame.mixer.Sound(buffer=amostras.tobytes())

    def tocar(self, tipo, intensidade):
        if not self.ativo:
            return
        canal = (self.bola if tipo == "bola" else self.parede).play()
        if canal:
            canal.set_volume(0.15 + 0.85 * intensidade if tipo == "bola" else 0.3 * intensidade)


_cache_esferas = {}


def sprite_esfera(raio, cor):
    """Desenha uma esfera iluminada (luz vindo de cima-esquerda) usando círculos
    concêntricos cada vez mais claros, cujos centros vão se deslocando em direção
    ao ponto de brilho. O resultado é guardado em cache para não redesenhar."""
    chave = (raio, cor)
    if chave in _cache_esferas:
        return _cache_esferas[chave]
    if len(_cache_esferas) > 6000:
        _cache_esferas.clear()

    tam = 2 * raio + 2
    surf = pygame.Surface((tam, tam), pygame.SRCALPHA)
    cx = cy = raio + 1
    hx, hy = cx - 0.38 * raio, cy - 0.38 * raio      # ponto de brilho
    for k in range(raio, 0, -1):
        t = k / raio                       # 1 na borda, ~0 no ponto de brilho
        px = hx + (cx - hx) * t
        py = hy + (cy - hy) * t
        luz = 0.45 + 0.8 * (1 - t)         # borda escura, centro claro
        espec = max(0.0, (0.22 - t) / 0.22)  # reflexo branco perto do brilho
        c = tuple(int(min(255, ci * min(1.0, luz) * (1 - espec) + 255 * espec)) for ci in cor)
        pygame.draw.circle(surf, c, (px, py), k)
    _cache_esferas[chave] = surf
    return surf


# As 12 arestas do cubo (pares de vértices) para desenhar a caixa
VERTICES = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
ARESTAS = [(i, j) for i in range(8) for j in range(i + 1, 8)
           if sum(VERTICES[i][k] != VERTICES[j][k] for k in range(3)) == 1]


# =============================================================================
# 8) DESENHO
# =============================================================================
def desenhar(tela, s, cam, fonte, pausado, E0, aneis, som_ligado):
    L = s.L
    larg, alt = tela.get_size()

    # --- Fundo com degradê vertical (mais claro embaixo) ---
    for yy in range(0, alt, 4):
        t = yy / alt
        pygame.draw.rect(tela, (int(8 + 14 * t), int(10 + 16 * t), int(20 + 22 * t)), (0, yy, larg, 4))

    camada = pygame.Surface((larg, alt), pygame.SRCALPHA)   # para desenhos transparentes

    # --- Chão (face y = 0) com quadriculado ---
    chao = [cam.projetar(px * L, 0, pz * L)[:2] for px, pz in ((0, 0), (1, 0), (1, 1), (0, 1))]
    pygame.draw.polygon(camada, (60, 90, 130, 70), chao)
    divisoes = 8
    for k in range(divisoes + 1):
        f = k / divisoes * L
        pygame.draw.line(camada, (110, 150, 200, 60), cam.projetar(f, 0, 0)[:2], cam.projetar(f, 0, L)[:2], 1)
        pygame.draw.line(camada, (110, 150, 200, 60), cam.projetar(0, 0, f)[:2], cam.projetar(L, 0, f)[:2], 1)

    # --- Sombras das bolas no chão ---
    # Cada bola projeta uma sombra logo abaixo dela (em y = 0). Quanto mais alta
    # a bola, mais fraca e espalhada a sombra: isso mostra a altura de cada uma.
    for i in range(len(s.x)):
        sx, sy, _, esc = cam.projetar(s.x[i], 0, s.z[i])
        altura_rel = s.y[i] / L
        w = s.r[i] * esc * (2.0 + 0.8 * altura_rel)
        h = w * abs(math.sin(cam.pitch)) * 1.1
        alfa = int(110 * (1 - 0.75 * altura_rel))
        pygame.draw.ellipse(camada, (0, 0, 0, alfa), (sx - w / 2, sy - h / 2, w, h))
    tela.blit(camada, (0, 0))

    # --- Arestas do cubo: separa as de trás (desenhadas antes das bolas, mais
    #     apagadas) das da frente (desenhadas depois, por cima das bolas) ---
    pts = [cam.projetar(vx * L, vy * L, vz * L) for vx, vy, vz in VERTICES]
    frente, tras = [], []
    for i, j in ARESTAS:
        prof_meio = (pts[i][2] + pts[j][2]) / 2
        (frente if prof_meio < cam.dist else tras).append((i, j))
    for i, j in tras:
        pygame.draw.line(tela, (60, 75, 105), pts[i][:2], pts[j][:2], 1)

    # --- Esferas, da mais distante para a mais próxima ("algoritmo do pintor") ---
    proj = []
    for i in range(len(s.x)):
        px, py, prof, esc = cam.projetar(s.x[i], s.y[i], s.z[i])
        proj.append((prof, px, py, s.r[i] * esc, i))
    proj.sort(reverse=True)

    prof_min, prof_max = cam.dist - 0.9 * L, cam.dist + 0.9 * L
    for prof, px, py, rr, i in proj:
        # Neblina: bolas distantes ficam mais escuras (em 8 níveis, por causa do cache)
        nevoa = min(1.0, max(0.0, (prof - prof_min) / (prof_max - prof_min)))
        luz = round((1.0 - 0.45 * nevoa) * 8) / 8
        # Flash da colisão: a cor vai em direção ao branco (em 5 níveis)
        fl = round(s.flash[i] * 5) / 5
        cor = tuple(int(c * luz + (255 - c * luz) * 0.75 * fl) for c in s.cor[i])
        raio = max(2, int(rr))
        tela.blit(sprite_esfera(raio, cor), (px - raio - 1, py - raio - 1))

    for i, j in frente:
        pygame.draw.line(tela, (140, 170, 220), pts[i][:2], pts[j][:2], 2)

    # --- Anéis de impacto no ponto de contato ---
    camada.fill((0, 0, 0, 0))
    for idade, x, y, z, inten in aneis:
        px, py, _, esc = cam.projetar(x, y, z)
        prog = idade / 0.35                         # 0 -> 1 ao longo da vida do anel
        raio = (6 + 40 * inten * prog) * esc * 2.2
        alfa = int(255 * (1 - prog) * (0.4 + 0.6 * inten))
        pygame.draw.circle(camada, (255, 240, 180, alfa), (px, py), max(2, raio), 2)
        if prog < 0.3:   # faísca no começo
            pygame.draw.circle(camada, (255, 255, 255, alfa), (px, py), max(2, 4 * esc * 2.2 * inten + 2))
    tela.blit(camada, (0, 0))

    # --- Textos ---
    E = s.energia_cinetica()
    textos = [
        f"3D | N = {len(s.x)}   dt = {s.p['dt']}   colisoes entre esferas = {s.num_colisoes}",
        f"Energia cinetica: {E:,.0f}  (variacao: {100 * (E - E0) / E0:+.6f} %)",
        "mouse/setas giram | A auto-rotacao | S som " + ("on" if som_ligado else "off")
        + " | ESPACO pausa | R reinicia | ESC sai" + ("   [PAUSADO]" if pausado else ""),
    ]
    for k, t in enumerate(textos):
        tela.blit(fonte.render(t, True, (230, 230, 230)), (10, 10 + 20 * k))
    pygame.display.flip()


# =============================================================================
# 9) LAÇO PRINCIPAL
# =============================================================================
def main():
    p = ler_parametros()
    if p["semente"] is not None:
        random.seed(p["semente"])

    pygame.mixer.pre_init(44100, -16, 1, 256)   # buffer pequeno = som sem atraso
    pygame.init()
    tela = pygame.display.set_mode((p["largura"], p["altura"]))
    pygame.display.set_caption("Simulação de colisões 3D")
    fonte = pygame.font.SysFont("consolas", 16)
    relogio = pygame.time.Clock()

    s = Sistema(p)
    cam = Camera(p["largura"], p["altura"], p["lado"])
    som = Som()
    som_ligado = som.ativo
    E0 = s.energia_cinetica()
    pausado = False
    auto_rotacao = True
    arrastando = False
    aneis = []           # anéis de impacto ativos: [idade, x, y, z, intensidade]
    dt_quadro = 1 / p["fps"]

    rodando = True
    while rodando:
        # --- Eventos ---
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
                    aneis.clear()
                elif ev.key == pygame.K_a:
                    auto_rotacao = not auto_rotacao
                elif ev.key == pygame.K_s and som.ativo:
                    som_ligado = not som_ligado
            elif ev.type == pygame.MOUSEBUTTONDOWN and ev.button == 1:
                arrastando = True
                auto_rotacao = False
            elif ev.type == pygame.MOUSEBUTTONUP and ev.button == 1:
                arrastando = False
            elif ev.type == pygame.MOUSEMOTION and arrastando:
                cam.yaw += ev.rel[0] * 0.01
                cam.pitch = max(-1.5, min(1.5, cam.pitch - ev.rel[1] * 0.01))

        teclas = pygame.key.get_pressed()
        if teclas[pygame.K_LEFT]:
            cam.yaw -= 0.03
        if teclas[pygame.K_RIGHT]:
            cam.yaw += 0.03
        if teclas[pygame.K_UP]:
            cam.pitch = max(-1.5, cam.pitch - 0.03)
        if teclas[pygame.K_DOWN]:
            cam.pitch = min(1.5, cam.pitch + 0.03)
        if auto_rotacao:
            cam.yaw += 0.004

        # --- Física ---
        if not pausado:
            for _ in range(p["passos_por_quadro"]):
                s.passo(p["dt"])

            # --- Efeitos das colisões deste quadro ---
            # Toca no máximo 4 sons por quadro (os mais fortes) para não virar ruído
            eventos = sorted(s.eventos, key=lambda e: -e[4])
            for tipo, x, y, z, inten in eventos[:4]:
                if som_ligado:
                    som.tocar(tipo, inten)
            for tipo, x, y, z, inten in eventos:
                if tipo == "bola":
                    aneis.append([0.0, x, y, z, inten])
            s.eventos.clear()

            # O flash das bolas e os anéis vão sumindo com o tempo
            for i in range(len(s.flash)):
                s.flash[i] = max(0.0, s.flash[i] - 3.0 * dt_quadro)
            for a in aneis:
                a[0] += dt_quadro
            aneis = [a for a in aneis if a[0] < 0.35]

        # --- Desenho ---
        desenhar(tela, s, cam, fonte, pausado, E0, aneis, som_ligado)
        relogio.tick(p["fps"])

    pygame.quit()


if __name__ == "__main__":
    main()
