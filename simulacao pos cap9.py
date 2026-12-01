"""
Simulação 3D de colisões entre esferas com Translação e Rotação.
Baseada nos Capítulos 9, 10, 11 e 12 do Halliday & Resnick (Vol. 1).

Como executar:
    python simulacao_3d.py
    python simulacao_3d.py --n 30 --atrito 0.3 --restituicao 0.95

Controles:
    arrastar mouse / setas -> gira a câmera
    A -> liga/desliga rotação automática da câmera
    S -> liga/desliga o som
    M -> alterna atrito tangencial (Cap. 11: acoplamento translação <-> rotação)
    E -> alterna elasticidade (Cap. 12: e = 1.0 vs e = 0.85)
    G -> liga/desliga gravidade e rolamento até equilíbrio estático (Cap. 11 e 12)
    ESPAÇO -> pausa / continua
    R -> reinicia
    ESC -> sai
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
    "n": 25,                 # número de esferas
    "lado": 420.0,           # lado do cubo (unidades)
    "largura": 1040,         # largura da janela (px)
    "altura": 720,           # altura da janela (px)
    "raio_min": 14.0,        # raio mínimo
    "raio_max": 26.0,        # raio máximo
    "vel_media": 150.0,      # velocidade linear média inicial (unid/s)
    "vel_angular_max": 4.5,  # velocidade angular inicial máxima (rad/s) - Cap. 10
    "atrito": 0.25,          # coeficiente de atrito tangencial nas colisões - Cap. 11
    "restituicao": 1.0,      # coeficiente de restituição (1.0 = elástico) - Cap. 9 e 12
    "gravidade": 0.0,        # aceleração da gravidade no eixo y (unid/s²) - Cap. 12
    "dt": 0.005,             # passo de integração (s)
    "passos_por_quadro": 4,  # subpassos por quadro
    "fps": 60,               # quadros por segundo
    "semente": None,         # semente aleatória
}


def ler_parametros():
    parser = argparse.ArgumentParser(description="Simulação 3D com rotação e translação")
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
# ÁLGEBRA VETORIAL 3D (para torque, produto vetorial e fórmula de Rodrigues)
# =============================================================================
def prod_vetorial(a, b):
    return (
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    )


def prod_escalar(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def rotacionar_rodrigues(v, eixo_unit, angulo):
    """Rotaciona o vetor 3D v em torno de eixo_unit pelo ângulo (rad)."""
    c = math.cos(angulo)
    s = math.sin(angulo)
    ux, uy, uz = eixo_unit
    vx, vy, vz = v
    dot = ux * vx + uy * vy + uz * vz
    cx, cy, cz = prod_vetorial(eixo_unit, v)
    return (
        vx * c + cx * s + ux * dot * (1.0 - c),
        vy * c + cy * s + uy * dot * (1.0 - c),
        vz * c + cz * s + uz * dot * (1.0 - c),
    )


def ortonormalizar(e1, e2):
    """Garante ortonormalidade da base local contra erros numéricos acumulados."""
    n1 = math.sqrt(prod_escalar(e1, e1)) or 1.0
    e1 = (e1[0] / n1, e1[1] / n1, e1[2] / n1)
    d = prod_escalar(e1, e2)
    e2 = (e2[0] - d * e1[0], e2[1] - d * e1[1], e2[2] - d * e1[2])
    n2 = math.sqrt(prod_escalar(e2, e2)) or 1.0
    e2 = (e2[0] / n2, e2[1] / n2, e2[2] / n2)
    e3 = prod_vetorial(e1, e2)
    return e1, e2, e3


# =============================================================================
# 2) ESTADO DO SISTEMA 3D: Translação + Rotação
# =============================================================================
class Sistema:
    def __init__(self, p):
        self.p = p
        self.L = p["lado"]
        self.mu = p["atrito"]
        self.e = p["restituicao"]
        self.g = p["gravidade"]
        self.inicializar()

    def inicializar(self):
        p, L = self.p, self.L
        # Translação (Cap. 9)
        self.x, self.y, self.z = [], [], []
        self.vx, self.vy, self.vz = [], [], []
        # Rotação 3D (Cap. 10): vetor velocidade angular (wx, wy, wz) e base local
        self.wx, self.wy, self.wz = [], [], []
        self.eixos = []  # lista de (e1, e2, e3) para desenhar a rotação
        # Geometria e inércia
        self.r, self.m, self.I, self.cor = [], [], [], []

        for i in range(p["n"]):
            raio = random.uniform(p["raio_min"], p["raio_max"])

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

            # Velocidade angular inicial aleatória (Cap. 10)
            w_max = p["vel_angular_max"]
            self.wx.append(random.uniform(-w_max, w_max))
            self.wy.append(random.uniform(-w_max, w_max))
            self.wz.append(random.uniform(-w_max, w_max))

            # Orientação inicial aleatória
            a1 = (random.uniform(-1, 1), random.uniform(-1, 1), random.uniform(-1, 1))
            a2 = (random.uniform(-1, 1), random.uniform(-1, 1), random.uniform(-1, 1))
            self.eixos.append(ortonormalizar(a1, a2))

            massa = raio ** 3
            self.r.append(raio)
            self.m.append(massa)
            # Esfera maciça homogênea (Halliday Cap. 10, Tab. 10-2): I = (2/5) * m * R²
            self.I.append(0.4 * massa * (raio ** 2))
            self.cor.append((random.randint(70, 250), random.randint(70, 250), random.randint(70, 250)))

        self.num_colisoes = 0
        self.flash = [0.0] * p["n"]
        self.eventos = []

    # -------------------------------------------------------------------------
    # 3) PASSO DE TEMPO
    # -------------------------------------------------------------------------
    def passo(self, dt):
        self.mover(dt)
        self.colisoes_paredes(dt)
        self.colisoes_esferas()

    def mover(self, dt):
        for i in range(len(self.x)):
            if self.g != 0.0:
                self.vy[i] -= self.g * dt  # eixo y aponta para cima no cubo 3D
            self.x[i] += self.vx[i] * dt
            self.y[i] += self.vy[i] * dt
            self.z[i] += self.vz[i] * dt

            # Atualiza orientação 3D da esfera pela velocidade angular omega (Cap. 10)
            wx, wy, wz = self.wx[i], self.wy[i], self.wz[i]
            w_mag = math.sqrt(wx * wx + wy * wy + wz * wz)
            if w_mag > 1e-8:
                u = (wx / w_mag, wy / w_mag, wz / w_mag)
                ang = w_mag * dt
                e1, e2, _ = self.eixos[i]
                e1 = rotacionar_rodrigues(e1, u, ang)
                e2 = rotacionar_rodrigues(e2, u, ang)
                self.eixos[i] = ortonormalizar(e1, e2)

    # -------------------------------------------------------------------------
    # 4) COLISÃO COM AS 6 PAREDES DO CUBO (Impulso normal + torque de atrito)
    # -------------------------------------------------------------------------
    def _impacto_parede_3d(self, i, n_parede, dt):
        """Resolve impacto da esfera i contra uma face do cubo de normal externa n_parede."""
        v = (self.vx[i], self.vy[i], self.vz[i])
        vn = prod_escalar(v, n_parede)
        if vn <= 0:
            return

        w = (self.wx[i], self.wy[i], self.wz[i])
        ri = self.r[i]
        r_contato = (ri * n_parede[0], ri * n_parede[1], ri * n_parede[2])

        # Velocidade do ponto de contato da esfera: v_c = v + w x (R * n_parede)
        wxn = prod_vetorial(w, r_contato)
        vc = (v[0] + wxn[0], v[1] + wxn[1], v[2] + wxn[2])
        vc_n = prod_escalar(vc, n_parede)
        vt = (vc[0] - vc_n * n_parede[0], vc[1] - vc_n * n_parede[1], vc[2] - vc_n * n_parede[2])
        vt_mag = math.sqrt(prod_escalar(vt, vt))

        # Impulso normal (Cap. 9 e 12)
        Jn = (1.0 + self.e) * self.m[i] * vn

        # Impulso tangencial por atrito (Cap. 11)
        Jt = (0.0, 0.0, 0.0)
        if vt_mag > 1e-9 and self.mu > 0.0:
            inv_eff_t = (1.0 / self.m[i]) + (ri ** 2) / self.I[i]
            jt_mag = min(self.mu * Jn, vt_mag / inv_eff_t)
            fator = -jt_mag / vt_mag
            Jt = (vt[0] * fator, vt[1] * fator, vt[2] * fator)

        # Impulso total na esfera: J = -Jn * n_parede + Jt
        Jx = -Jn * n_parede[0] + Jt[0]
        Jy = -Jn * n_parede[1] + Jt[1]
        Jz = -Jn * n_parede[2] + Jt[2]

        self.vx[i] += Jx / self.m[i]
        self.vy[i] += Jy / self.m[i]
        self.vz[i] += Jz / self.m[i]

        # Impulso angular: Delta L = r_contato x Jt
        dL = prod_vetorial(r_contato, Jt)
        self.wx[i] += dL[0] / self.I[i]
        self.wy[i] += dL[1] / self.I[i]
        self.wz[i] += dL[2] / self.I[i]

        # Amortecimento leve de rolamento no chão quando gravidade está ativa (Cap. 12)
        if self.g > 0.0 and n_parede[1] < -0.5:
            fator_rol = max(0.0, 1.0 - 0.5 * dt)
            self.vx[i] *= fator_rol
            self.vz[i] *= fator_rol
            self.wx[i] *= fator_rol
            self.wy[i] *= fator_rol
            self.wz[i] *= fator_rol

        self.eventos.append(("parede", self.x[i], self.y[i], self.z[i],
                             min(1.0, vn / (2 * self.p["vel_media"]))))

    def colisoes_paredes(self, dt):
        L = self.L
        for i in range(len(self.x)):
            r = self.r[i]
            if self.x[i] - r < 0:
                self.x[i] = r
                self._impacto_parede_3d(i, (-1.0, 0.0, 0.0), dt)
            elif self.x[i] + r > L:
                self.x[i] = L - r
                self._impacto_parede_3d(i, (1.0, 0.0, 0.0), dt)

            if self.y[i] - r < 0:
                self.y[i] = r
                self._impacto_parede_3d(i, (0.0, -1.0, 0.0), dt)
            elif self.y[i] + r > L:
                self.y[i] = L - r
                self._impacto_parede_3d(i, (0.0, 1.0, 0.0), dt)

            if self.z[i] - r < 0:
                self.z[i] = r
                self._impacto_parede_3d(i, (0.0, 0.0, -1.0), dt)
            elif self.z[i] + r > L:
                self.z[i] = L - r
                self._impacto_parede_3d(i, (0.0, 0.0, 1.0), dt)

    # -------------------------------------------------------------------------
    # 5) COLISÃO ENTRE ESFERAS EM 3D (Cap. 9, 10, 11 e 12)
    # -------------------------------------------------------------------------
    def colisoes_esferas(self):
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
        m1, m2 = self.m[i], self.m[j]
        I1, I2 = self.I[i], self.I[j]
        r1, r2 = self.r[i], self.r[j]
        n_vec = (dx / dist, dy / dist, dz / dist)

        # Separação posicional
        sobre = soma_r - dist
        a = sobre * m2 / (m1 + m2)
        b = sobre * m1 / (m1 + m2)
        self.x[i] -= n_vec[0] * a; self.y[i] -= n_vec[1] * a; self.z[i] -= n_vec[2] * a
        self.x[j] += n_vec[0] * b; self.y[j] += n_vec[1] * b; self.z[j] += n_vec[2] * b

        # Velocidade relativa dos centros
        dv = (self.vx[i] - self.vx[j], self.vy[i] - self.vy[j], self.vz[i] - self.vz[j])
        v_rel_n = prod_escalar(dv, n_vec)
        if v_rel_n <= 0:
            return

        # Velocidade relativa no ponto de contato: dv + (R1*w1 + R2*w2) x n (Cap. 11)
        w_soma = (
            r1 * self.wx[i] + r2 * self.wx[j],
            r1 * self.wy[i] + r2 * self.wy[j],
            r1 * self.wz[i] + r2 * self.wz[j],
        )
        rot_term = prod_vetorial(w_soma, n_vec)
        v_rel_c = (dv[0] + rot_term[0], dv[1] + rot_term[1], dv[2] + rot_term[2])
        v_rel_t = (
            v_rel_c[0] - v_rel_n * n_vec[0],
            v_rel_c[1] - v_rel_n * n_vec[1],
            v_rel_c[2] - v_rel_n * n_vec[2],
        )
        vt_mag = math.sqrt(prod_escalar(v_rel_t, v_rel_t))

        # Impulso normal (Cap. 9 e 12)
        inv_m_sum = (1.0 / m1) + (1.0 / m2)
        Jn = (1.0 + self.e) * v_rel_n / inv_m_sum

        # Impulso tangencial por atrito (Cap. 11)
        Jt = (0.0, 0.0, 0.0)
        if vt_mag > 1e-9 and self.mu > 0.0:
            inv_eff_t = inv_m_sum + (r1 ** 2) / I1 + (r2 ** 2) / I2
            jt_mag = min(self.mu * Jn, vt_mag / inv_eff_t)
            fator = -jt_mag / vt_mag
            Jt = (v_rel_t[0] * fator, v_rel_t[1] * fator, v_rel_t[2] * fator)

        # Impulso total sobre a esfera i (e oposto sobre j)
        Jx = -Jn * n_vec[0] + Jt[0]
        Jy = -Jn * n_vec[1] + Jt[1]
        Jz = -Jn * n_vec[2] + Jt[2]

        self.vx[i] += Jx / m1; self.vy[i] += Jy / m1; self.vz[i] += Jz / m1
        self.vx[j] -= Jx / m2; self.vy[j] -= Jy / m2; self.vz[j] -= Jz / m2

        # Impulso angular: Delta L = (R * n) x Jt (conserva L_total entre i e j)
        nxJt = prod_vetorial(n_vec, Jt)
        self.wx[i] += (r1 * nxJt[0]) / I1; self.wy[i] += (r1 * nxJt[1]) / I1; self.wz[i] += (r1 * nxJt[2]) / I1
        self.wx[j] += (r2 * nxJt[0]) / I2; self.wy[j] += (r2 * nxJt[1]) / I2; self.wz[j] += (r2 * nxJt[2]) / I2

        self.num_colisoes += 1

        intensidade = min(1.0, v_rel_n / (2 * self.p["vel_media"]))
        self.flash[i] = max(self.flash[i], intensidade)
        self.flash[j] = max(self.flash[j], intensidade)
        self.eventos.append(("bola", self.x[i] + n_vec[0] * r1, self.y[i] + n_vec[1] * r1,
                             self.z[i] + n_vec[2] * r1, intensidade))

    # -------------------------------------------------------------------------
    # 6) GRANDEZAS CONSERVADAS (Cap. 9, 10 e 11)
    # -------------------------------------------------------------------------
    def energias(self):
        k_trans = sum(
            0.5 * self.m[i] * (self.vx[i] ** 2 + self.vy[i] ** 2 + self.vz[i] ** 2)
            for i in range(len(self.x))
        )
        k_rot = sum(
            0.5 * self.I[i] * (self.wx[i] ** 2 + self.wy[i] ** 2 + self.wz[i] ** 2)
            for i in range(len(self.x))
        )
        return k_trans, k_rot, k_trans + k_rot

    def momento_angular_modulo(self):
        """Módulo do momento angular total L = sum(r_i x m_i v_i + I_i w_i)."""
        meio = self.L / 2.0
        Lx = Ly = Lz = 0.0
        for i in range(len(self.x)):
            r_rel = (self.x[i] - meio, self.y[i] - meio, self.z[i] - meio)
            p_vec = (self.m[i] * self.vx[i], self.m[i] * self.vy[i], self.m[i] * self.vz[i])
            L_orb = prod_vetorial(r_rel, p_vec)
            Lx += L_orb[0] + self.I[i] * self.wx[i]
            Ly += L_orb[1] + self.I[i] * self.wy[i]
            Lz += L_orb[2] + self.I[i] * self.wz[i]
        return math.sqrt(Lx * Lx + Ly * Ly + Lz * Lz)


# =============================================================================
# 7) CÂMERA 3D
# =============================================================================
class Camera:
    def __init__(self, largura, altura, lado):
        self.cx, self.cy = largura / 2, altura / 2 + 20
        self.yaw = 0.6
        self.pitch = -0.4
        self.dist = 2.2 * lado
        self.foco = 1.1 * min(largura, altura)
        self.meio = lado / 2

    def rotacionar_vetor(self, vx, vy, vz):
        c, s = math.cos(self.yaw), math.sin(self.yaw)
        vx, vz = c * vx + s * vz, -s * vx + c * vz
        c, s = math.cos(self.pitch), math.sin(self.pitch)
        vy, vz = c * vy - s * vz, s * vy + c * vz
        return vx, vy, vz

    def projetar(self, x, y, z):
        vx, vy, vz = self.rotacionar_vetor(x - self.meio, y - self.meio, z - self.meio)
        prof = vz + self.dist
        escala = self.foco / prof
        return self.cx + vx * escala, self.cy - vy * escala, prof, escala


# =============================================================================
# 8) SOM E SPRITES DAS ESFERAS
# =============================================================================
class Som:
    def __init__(self):
        self.ativo = False
        try:
            pygame.mixer.init(frequency=44100, size=-16, channels=1)
            freq, _, canais = pygame.mixer.get_init()
            self.bola = self._criar(freq, canais, 1800, 0.045)
            self.parede = self._criar(freq, canais, 700, 0.03)
            pygame.mixer.set_num_channels(16)
            self.ativo = True
        except Exception:
            pass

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
    chave = (raio, cor)
    if chave in _cache_esferas:
        return _cache_esferas[chave]
    if len(_cache_esferas) > 6000:
        _cache_esferas.clear()

    tam = 2 * raio + 2
    surf = pygame.Surface((tam, tam), pygame.SRCALPHA)
    cx = cy = raio + 1
    hx, hy = cx - 0.38 * raio, cy - 0.38 * raio
    for k in range(raio, 0, -1):
        t = k / raio
        px = hx + (cx - hx) * t
        py = hy + (cy - hy) * t
        luz = 0.45 + 0.8 * (1 - t)
        espec = max(0.0, (0.22 - t) / 0.22)
        c = tuple(int(min(255, ci * min(1.0, luz) * (1 - espec) + 255 * espec)) for ci in cor)
        pygame.draw.circle(surf, c, (px, py), k)
    _cache_esferas[chave] = surf
    return surf


VERTICES = [(a, b, c) for a in (0, 1) for b in (0, 1) for c in (0, 1)]
ARESTAS = [(i, j) for i in range(8) for j in range(i + 1, 8)
           if sum(VERTICES[i][k] != VERTICES[j][k] for k in range(3)) == 1]

# Pré-calcula ângulos para desenhar o equador giratório de cada esfera 3D
ANGS_EQUADOR = [2 * math.pi * k / 18 for k in range(19)]
COS_EQ = [math.cos(a) for a in ANGS_EQUADOR]
SIN_EQ = [math.sin(a) for a in ANGS_EQUADOR]


# =============================================================================
# 9) DESENHO
# =============================================================================
def desenhar(tela, s, cam, fonte, pausado, K0, aneis, som_ligado):
    L = s.L
    larg, alt = tela.get_size()

    for yy in range(0, alt, 4):
        t = yy / alt
        pygame.draw.rect(tela, (int(8 + 14 * t), int(10 + 16 * t), int(20 + 22 * t)), (0, yy, larg, 4))

    camada = pygame.Surface((larg, alt), pygame.SRCALPHA)

    # Chão quadriculado
    chao = [cam.projetar(px * L, 0, pz * L)[:2] for px, pz in ((0, 0), (1, 0), (1, 1), (0, 1))]
    pygame.draw.polygon(camada, (60, 90, 130, 70), chao)
    for k in range(9):
        f = k / 8 * L
        pygame.draw.line(camada, (110, 150, 200, 60), cam.projetar(f, 0, 0)[:2], cam.projetar(f, 0, L)[:2], 1)
        pygame.draw.line(camada, (110, 150, 200, 60), cam.projetar(0, 0, f)[:2], cam.projetar(L, 0, f)[:2], 1)

    # Sombras no chão
    for i in range(len(s.x)):
        sx, sy, _, esc = cam.projetar(s.x[i], 0, s.z[i])
        altura_rel = s.y[i] / L
        w = s.r[i] * esc * (2.0 + 0.8 * altura_rel)
        h = w * abs(math.sin(cam.pitch)) * 1.1
        alfa = int(110 * (1 - 0.75 * altura_rel))
        pygame.draw.ellipse(camada, (0, 0, 0, alfa), (sx - w / 2, sy - h / 2, w, h))
    tela.blit(camada, (0, 0))

    # Arestas traseiras do cubo
    pts = [cam.projetar(vx * L, vy * L, vz * L) for vx, vy, vz in VERTICES]
    frente, tras = [], []
    for i, j in ARESTAS:
        prof_meio = (pts[i][2] + pts[j][2]) / 2
        (frente if prof_meio < cam.dist else tras).append((i, j))
    for i, j in tras:
        pygame.draw.line(tela, (60, 75, 105), pts[i][:2], pts[j][:2], 1)

    # Esferas ordenadas da mais distante para a mais próxima
    proj = []
    for i in range(len(s.x)):
        px, py, prof, esc = cam.projetar(s.x[i], s.y[i], s.z[i])
        proj.append((prof, px, py, s.r[i] * esc, esc, i))
    proj.sort(reverse=True)

    prof_min, prof_max = cam.dist - 0.9 * L, cam.dist + 0.9 * L
    for prof, px, py, rr, esc, i in proj:
        nevoa = min(1.0, max(0.0, (prof - prof_min) / (prof_max - prof_min)))
        luz = round((1.0 - 0.45 * nevoa) * 8) / 8
        fl = round(s.flash[i] * 5) / 5
        cor = tuple(int(c * luz + (255 - c * luz) * 0.75 * fl) for c in s.cor[i])
        raio = max(2, int(rr))
        tela.blit(sprite_esfera(raio, cor), (px - raio - 1, py - raio - 1))

        # Desenha faixa equatorial e polo girando em 3D (hemisfério frontal visível)
        if raio >= 6:
            e1, e2, e3 = s.eixos[i]
            ri = s.r[i]
            seg = []
            for c_eq, s_eq in zip(COS_EQ, SIN_EQ):
                dx = ri * (c_eq * e1[0] + s_eq * e2[0])
                dy = ri * (c_eq * e1[1] + s_eq * e2[1])
                dz = ri * (c_eq * e1[2] + s_eq * e2[2])
                rx, ry, rz = cam.rotacionar_vetor(dx, dy, dz)
                if rz <= 0.1 * ri:  # face voltada para a câmera
                    seg.append((px + rx * esc, py - ry * esc))
                else:
                    if len(seg) >= 2:
                        pygame.draw.lines(tela, (245, 245, 245), False, seg, max(1, raio // 9))
                    seg = []
            if len(seg) >= 2:
                pygame.draw.lines(tela, (245, 245, 245), False, seg, max(1, raio // 9))

            # Polo norte local (+e3)
            px3, py3, pz3 = cam.rotacionar_vetor(ri * e3[0], ri * e3[1], ri * e3[2])
            if pz3 <= 0:
                pygame.draw.circle(tela, (255, 255, 255), (int(px + px3 * esc), int(py - py3 * esc)), max(2, raio // 6))

    for i, j in frente:
        pygame.draw.line(tela, (140, 170, 220), pts[i][:2], pts[j][:2], 2)

    # Anéis de impacto
    camada.fill((0, 0, 0, 0))
    for idade, x, y, z, inten in aneis:
        px, py, _, esc = cam.projetar(x, y, z)
        prog = idade / 0.35
        raio = (6 + 40 * inten * prog) * esc * 2.2
        alfa = int(255 * (1 - prog) * (0.4 + 0.6 * inten))
        pygame.draw.circle(camada, (255, 240, 180, alfa), (px, py), max(2, raio), 2)
    tela.blit(camada, (0, 0))

    k_trans, k_rot, k_tot = s.energias()
    L_mod = s.momento_angular_modulo()
    textos = [
        f"3D | N={len(s.x)} | Colisoes={s.num_colisoes} | Atrito(mu)={s.mu:.2f} | Restituicao(e)={s.e:.2f} | g={s.g:.0f}",
        f"K_trans (Cap.9): {k_trans:,.0f} | K_rot (Cap.10): {k_rot:,.0f} | K_total (Cap.11): {k_tot:,.0f} ({100*(k_tot-K0)/K0:+.2f}%)",
        f"|L_total| (Cap.11): {L_mod:,.0f}",
        "mouse/setas giram | M atrito | E elasticidade | G gravidade | A auto-cam | S som | ESPACO pausa | R reinicia"
        + (" [PAUSADO]" if pausado else ""),
    ]
    for k, t in enumerate(textos):
        tela.blit(fonte.render(t, True, (235, 235, 235)), (10, 8 + 19 * k))
    pygame.display.flip()


# =============================================================================
# 10) LAÇO PRINCIPAL
# =============================================================================
def main():
    p = ler_parametros()
    if p["semente"] is not None:
        random.seed(p["semente"])

    pygame.mixer.pre_init(44100, -16, 1, 256)
    pygame.init()
    tela = pygame.display.set_mode((p["largura"], p["altura"]))
    pygame.display.set_caption("Simulação 3D - Translação e Rotação (Halliday Cap. 9 a 12)")
    fonte = pygame.font.SysFont("consolas", 15)
    relogio = pygame.time.Clock()

    s = Sistema(p)
    cam = Camera(p["largura"], p["altura"], p["lado"])
    som = Som()
    som_ligado = som.ativo
    _, _, K0 = s.energias()
    pausado = False
    auto_rotacao = True
    arrastando = False
    aneis = []
    dt_quadro = 1 / p["fps"]

    rodando = True
    while rodando:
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
                    _, _, K0 = s.energias()
                    aneis.clear()
                elif ev.key == pygame.K_a:
                    auto_rotacao = not auto_rotacao
                elif ev.key == pygame.K_s and som.ativo:
                    som_ligado = not som_ligado
                elif ev.key == pygame.K_m:
                    s.mu = 0.0 if s.mu > 0 else 0.25
                elif ev.key == pygame.K_e:
                    s.e = 0.85 if s.e == 1.0 else 1.0
                elif ev.key == pygame.K_g:
                    s.g = 350.0 if s.g == 0.0 else 0.0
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

        if not pausado:
            for _ in range(p["passos_por_quadro"]):
                s.passo(p["dt"])

            eventos = sorted(s.eventos, key=lambda e: -e[4])
            for tipo, x, y, z, inten in eventos[:4]:
                if som_ligado:
                    som.tocar(tipo, inten)
            for tipo, x, y, z, inten in eventos:
                if tipo == "bola":
                    aneis.append([0.0, x, y, z, inten])
            s.eventos.clear()

            for i in range(len(s.flash)):
                s.flash[i] = max(0.0, s.flash[i] - 3.0 * dt_quadro)
            for a in aneis:
                a[0] += dt_quadro
            aneis = [a for a in aneis if a[0] < 0.35]

        desenhar(tela, s, cam, fonte, pausado, K0, aneis, som_ligado)
        relogio.tick(p["fps"])

    pygame.quit()


if __name__ == "__main__":
    main()