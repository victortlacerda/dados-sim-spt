"""
Abordagem energética de Odebrecht, Schnaid, Rocha & Bernardes (2005) e a força dinâmica de reação
do solo (Schnaid, Odebrecht, Lobo).

Energia potencial efetivamente entregue ao amostrador num golpe com penetração permanente Δρ:

    E_amostrador = η3 · [ η1 · (H + Δρ) · Mm · g  +  η2 · Δρ · Mh · g ]

    H  = altura de queda nominal (0,75 m)         Mm = massa do martelo (65 kg)
    Δρ = penetração permanente do golpe (m)       Mh = massa das hastes (+ cabeça e amostrador)
    η1 = eficiência do martelo (≈ 0,76 no sistema manual brasileiro; = ER medido no topo)
    η2 = eficiência das hastes (≈ 1)
    η3 = eficiência do sistema = 1 − 0,0042·ℓ     (ℓ = comprimento das hastes, m)

Força dinâmica média de reação do solo:   Fd = E_amostrador / Δρ

Com o simulador, cada termo tem um valor "verdadeiro" para comparar:
    E_amostrador verdadeira = trabalho total das forças do solo sobre o amostrador (estático + viscoso)
    η3 verdadeiro          = E_amostrador verdadeira / [η1·(H+Δρ)·Mm·g + Δρ·Mh·g]
    Fd verdadeira          = E_amostrador verdadeira / Δρ   (comparada com a resistência estática Ru)
"""
from __future__ import annotations

G = 9.81
H_NOM = 0.75
M_MARTELO = 65.0
ETA1_MANUAL_BR = 0.761
ETA2 = 1.0


def eta3_odebrecht(ell: float) -> float:
    return 1.0 - 0.0042 * ell


def energia_amostrador(drho: float, ell: float, Mh: float, eta1: float = ETA1_MANUAL_BR,
                       eta2: float = ETA2, eta3: float | None = None,
                       Mm: float = M_MARTELO, H: float = H_NOM) -> float:
    e3 = eta3_odebrecht(ell) if eta3 is None else eta3
    return e3 * (eta1 * (H + drho) * Mm * G + eta2 * drho * Mh * G)


def parcela_potencial(drho: float, Mh: float, eta1: float, Mm: float = M_MARTELO, H: float = H_NOM) -> float:
    """O termo entre colchetes (sem η3): a energia que a teoria diz que entra no sistema."""
    return eta1 * (H + drho) * Mm * G + drho * Mh * G


def forca_dinamica(E: float, drho: float) -> float:
    return E / drho if drho > 0 else float("nan")


def N60(N: float, ER: float) -> float:
    return N * ER / 0.60
