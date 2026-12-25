#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# =============================================================================
#  DOE — Plans d'expériences — Raspberry Pi 5 et Windows
#  Application de bureau (Tkinter). Les calculs sont délégués à R (cli_doe.R).
#   1. Plan de criblage (Plackett-Burman, fractions) : repérer les facteurs influents
#   2. Plans factoriels complets et fractionnaires : matrice, analyse, graphiques, interactions, optimisation du modèle, prévision
#   3. Plans de Taguchi (tableaux orthogonaux, rapport signal/bruit) : mêmes fonctions
#   4. Plans de surface de réponse (composite centré, Box-Behnken)
#   5. Plans de mélange (réseau simplexe, centroïde, sommets extrêmes)
#   Monte-Carlo pour visualiser la propagation de la variabilité des facteurs vers la réponse
#
#  Dépendances : Python 3 + Tkinter (python3-tk) ; R + jsonlite (r-base, r-cran-jsonlite)
#                reportlab (rapport PDF)  sudo apt install -y python3-reportlab
#                Pillow (facultatif, affichage des graphiques)
#                openpyxl (facultatif, lecture des fichiers .xlsx)  sudo apt install -y python3-openpyxl
#  Windows     : Python 3.11+ (avec Tcl/Tk), R >= 4.2 (ou dossier R-portable à côté du programme) avec jsonlite ; pip install pillow reportlab openpyxl (openpyxl : facultatif, lecture des fichiers .xlsx)
#  Lancement   : python3 doe.py   (Windows : py doe.py)
#  Auteur  : Jean-François BRUNET – JFBConseils – Novembre & Décembre 2026
#  Version Année_MoisIndice : 2026_12A
#  Rev.    : Décembre 2026 (protocole de validation) ;
# =============================================================================

import atexit
import base64
import csv
import datetime
import html
import json
import math
import os
import queue
import re
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import zipfile
from pathlib import Path

EST_WINDOWS = os.name == "nt"
# exécutable figé (PyInstaller) : les fichiers R, les icônes et R-portable sont à côté de l'exécutable
DOSSIER = Path(sys.executable).resolve().parent if getattr(sys, "frozen", False) else Path(__file__).resolve().parent
ONGLET_DEFAUT = "factoriel"          # famille affichée à l'ouverture
DUREE_ACCUEIL = 4.0                  # durée minimale d'affichage de l'écran d'accueil (secondes)
ICONE = DOSSIER / "icons" / "DOE.png"
SCRIPT_R = DOSSIER / "cli_doe.R"
FICHIERS_R = ("cli_doe.R", "plans_doe.R", "moteur_doe.R", "graphiques_doe.R", "taguchi_doe.R", "montecarlo_doe.R")
TITRE = "DOE — Plans d'expériences"
EXT_PROJET = ".proj"
EXT_PROJET_ANCIEN = ".doeproj"       # anciens projets : toujours ouverts
FORMAT_PROJET = "DOE"
VERSION_PROJET = 1
MAX_ESSAIS = 5000
SYSTEME = ("Ordre_essai", "Ordre_standard", "Bloc", "Type_point")      # colonnes gérées par le programme
RESERVES = {c.lower() for c in SYSTEME}


def basculer_selection(lb):
    """Listbox à sélection multiple : un clic sur une ligne la sélectionne, un second clic la désélectionne."""
    def clic(ev):
        i = lb.nearest(ev.y)
        if i < 0 or i >= lb.size():
            return "break"
        if lb.selection_includes(i):
            lb.selection_clear(i)
        else:
            lb.selection_set(i)
        lb.focus_set()
        return "break"
    lb.bind("<Button-1>", clic)
    lb.bind("<Double-Button-1>", clic)
    lb.bind("<B1-Motion>", lambda ev: "break")


class ErreurDOE(Exception):
    """Erreur destinée à l'utilisateur (message lisible)."""


# =============================================================================
#  Nombres et mise en forme
# =============================================================================
def lire_nombre(texte, nom="valeur"):
    """Nombre saisi (virgule ou point décimal) ; chaîne vide -> None."""
    if texte is None:
        return None
    t = str(texte).strip().replace(" ", "").replace(" ", "")
    if t == "":
        return None
    try:
        v = float(t.replace(",", "."))
    except ValueError:
        raise ErreurDOE(f"Valeur numérique invalide pour {nom} : « {texte} ».")
    if math.isnan(v) or math.isinf(v):
        raise ErreurDOE(f"Valeur numérique invalide pour {nom} : « {texte} ».")
    return v


def est_nombre(texte):
    try:
        return lire_nombre(texte) is not None
    except ErreurDOE:
        return False


def lire_alpha(texte):
    t = str(texte or "").strip()
    pct = t.endswith("%")
    v = lire_nombre(t.rstrip("%").strip(), "le risque α")
    if v is None:
        raise ErreurDOE("Saisir le risque α.")
    if pct or v >= 1:
        v /= 100
    if not (0 < v < 0.5):
        raise ErreurDOE("Le risque α doit être compris entre 0 et 0,5.")
    return v


def fmt_nombre(v, chiffres=5):
    if v is None:
        return "—"
    if isinstance(v, bool):
        return "oui" if v else "non"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v):
            return "—"
        if v == int(v) and abs(v) < 1e9:
            return str(int(v))
        return f"{v:.{chiffres}g}".replace(".", ",")
    return str(v)


LIBELLES = {"p_value": "p-value", "Contribution_pct": "Contribution (%)", "Contribution_pure_pct": "Contribution pure (%)",
            "IC_inf": "IC inf.", "IC_sup": "IC sup.", "Valeur_codée": "Valeur codée", "Valeur_réelle": "Valeur réelle",
            "RSB": "RSB (dB)", "t_Lenth": "t de Lenth", "Somme_carrés_séq": "SomCar séquentielle", "Somme_carrés": "Somme des carrés", "Carré_moyen": "Carré moyen",
            "Part_de_la_variance_pct": "Part de la variance (%)", "Tirages_hors_domaine_pct": "Tirages hors domaine (%)",
            "Erreur_type": "Erreur type", "Ecart_type": "Écart-type", "Écart_type": "Écart-type"}


def libelle(c):
    return LIBELLES.get(c, str(c).replace("_", " "))


def fmt_cellule(nom, v, libre=False):
    if (not libre and isinstance(v, (int, float)) and not isinstance(v, bool) and str(nom).lower().startswith("p_")):
        return "< 0,0001" if v < 1e-4 else f"{v:.4f}".replace(".", ",")
    return fmt_nombre(v)


def table_texte(cols, rows, libre=False):
    cellules = [[fmt_cellule(c, v, libre) for c, v in zip(cols, r)] for r in rows]
    ent = [str(c) if libre else libelle(c) for c in cols]
    larg = [max(len(ent[i]), *(len(r[i]) for r in cellules)) if cellules else len(ent[i]) for i in range(len(cols))]

    def ligne(vals):
        return "  ".join(v.ljust(larg[i]) if i == 0 else v.rjust(larg[i]) for i, v in enumerate(vals))
    return "\n".join([ligne(ent), "  ".join("-" * w for w in larg)] + [ligne(r) for r in cellules])


def _cellules(v):
    """Colonne d'un tableau : une valeur isolée (ou manquante) devient une colonne d'une ligne."""
    if v is None:
        return [None]
    return _liste(v)


def _liste(v):
    if v is None:
        return []
    if isinstance(v, (list, tuple)):
        return list(v)
    if isinstance(v, dict):
        return list(v.values())
    return [v]


# =============================================================================
#  Fractions factorielles : générateurs et résolution
# =============================================================================
# {nombre de facteurs: [générateurs, ...]} — la fraction de résolution la plus élevée pour chaque nombre d'essais
FRACTIONS = {
    3: [["C=AB"]],
    4: [["D=ABC"]],
    5: [["E=ABCD"], ["D=AB", "E=AC"]],
    6: [["F=ABCDE"], ["E=ABC", "F=BCD"], ["D=AB", "E=AC", "F=BC"]],
    7: [["G=ABCDEF"], ["F=ABCD", "G=ABDE"], ["E=ABC", "F=BCD", "G=ACD"], ["D=AB", "E=AC", "F=BC", "G=ABC"]],
    8: [["G=ABCD", "H=ABEF"], ["F=ABC", "G=ABD", "H=BCDE"], ["E=BCD", "F=ACD", "G=ABC", "H=ABD"]],
    9: [["G=ABCD", "H=ACEF", "I=CDEF"], ["F=BCDE", "G=ACDE", "H=ABDE", "I=ABCE"], ["E=ABC", "F=BCD", "G=ACD", "H=ABD", "I=ABCD"]],
    10: [["G=BCDF", "H=ACDF", "I=ABDE", "J=ABCE"], ["F=ABCD", "G=ABCE", "H=ABDE", "I=ACDE", "J=BCDE"],
         ["E=ABC", "F=BCD", "G=ACD", "H=ABD", "I=ABCD", "J=AB"]],
    11: [["G=CDE", "H=ABCD", "I=ABF", "J=BDEF", "K=ADEF"], ["F=ABC", "G=BCD", "H=CDE", "I=ACD", "J=ADE", "K=BDE"],
         ["E=ABC", "F=BCD", "G=ACD", "H=ABD", "I=ABCD", "J=AB", "K=AC"]],
}
ROMAIN = {3: "III", 4: "IV", 5: "V", 6: "VI", 7: "VII", 8: "VIII"}


def resolution_fraction(k, gens):
    """Résolution d'une fraction 2^(k-p) d'après ses générateurs (None si invalide)."""
    try:
        mots = []
        for g in gens:
            cible, rhs = g.replace(" ", "").upper().split("=")
            rhs = rhs.lstrip("+-")
            m = 1 << (ord(cible) - 65)
            for ch in rhs:
                m ^= 1 << (ord(ch) - 65)
            mots.append(m)
        mini = 99
        for s in range(1, 2 ** len(mots)):
            m = 0
            for j, w in enumerate(mots):
                if s >> j & 1:
                    m ^= w
            mini = min(mini, bin(m).count("1"))
        return mini
    except Exception:
        return None


def options_fractions(k, res_max=99):
    """Liste de (libellé, générateurs) pour k facteurs."""
    out = []
    for gens in FRACTIONS.get(k, []):
        p = len(gens)
        r = resolution_fraction(k, gens)
        if r is None or r > res_max:
            continue
        out.append((f"2^({k}−{p}) — {2 ** (k - p)} essais — résolution {ROMAIN.get(r, r)}", gens))
    return out


def mots_definissants(gens):
    """Mots de la relation de définition (masques de bits sur les lettres), tous les produits de générateurs ; [] si invalide."""
    mots = []
    for g in gens:
        cible, rhs = g.replace(" ", "").upper().split("=")
        m = 1 << (ord(cible) - 65)
        for ch in rhs.lstrip("+-"):
            m ^= 1 << (ord(ch) - 65)
        mots.append(m)
    out = []
    for s_ in range(1, 2 ** len(mots)):
        m = 0
        for j, w in enumerate(mots):
            if s_ >> j & 1:
                m ^= w
        out.append(m)
    return out


def _mot(m, k):
    return "".join(chr(65 + i) for i in range(k) if m >> i & 1)


# couleur selon la résolution : rouge (III ou moins), orange (IV), vert (V et plus, plan complet)
COULEURS_RESOLUTION = {"rouge": "#e57373", "orange": "#ffb74d", "vert": "#81c784", "vide": "#eeeeee"}


def couleur_resolution(r):
    return "vert" if r is None or r >= 5 else ("orange" if r == 4 else "rouge")


def phrase_resolution(r):
    if r is None:
        return "Plan complet : tous les effets principaux et toutes les interactions sont estimables sans confusion."
    if r >= 5:
        return (f"Résolution {ROMAIN.get(r, r)} : les effets principaux ne sont confondus qu'avec des interactions d'ordre élevé "
                "et les interactions à 2 facteurs ne sont pas confondues entre elles ni avec un effet principal. Choix sûr.")
    if r == 4:
        return ("Résolution IV : les effets principaux ne sont pas confondus avec des interactions à 2 facteurs, mais les interactions à 2 facteurs "
                "sont confondues entre elles. À retenir si les interactions sont peu probables ou si l'on prévoit de compléter le plan.")
    return ("Résolution III : les effets principaux sont confondus avec des interactions à 2 facteurs. "
            "À réserver au criblage, quand on suppose que les interactions sont négligeables.")


def table_alias(k, gens, ordre_max=2):
    """Texte : relation de définition et alias des effets jusqu'à l'ordre ordre_max (alias d'ordre ≤ 3 affichés)."""
    mots = mots_definissants(gens)
    lignes = ["Relation de définition : I = " + " = ".join(_mot(w, k) for w in sorted(mots, key=lambda w: (bin(w).count("1"), w))), ""]
    from itertools import combinations
    for n in range(1, ordre_max + 1):
        for comb in combinations(range(k), n):
            e = sum(1 << i for i in comb)
            al = sorted({e ^ w for w in mots}, key=lambda w: (bin(w).count("1"), w))
            al = [_mot(w, k) for w in al if bin(w).count("1") <= 3]
            lignes.append(f"{_mot(e, k)}" + (" = " + " = ".join(al) if al else " (sans alias d'ordre ≤ 3)"))
        lignes.append("")
    return "\n".join(lignes).rstrip()


def cellules_table(complets=True):
    """{(k, essais): (résolution ou None si plan complet, générateurs ou None)} pour k de 2 à 11 et 4 à 128 essais."""
    d = {}
    if complets:
        for k in range(2, 8):
            d[(k, 2 ** k)] = (None, None)
    for k, liste in FRACTIONS.items():
        for gens in liste:
            n = 2 ** (k - len(gens))
            if 4 <= n <= 128:
                r = resolution_fraction(k, gens)
                if r is not None:
                    d[(k, n)] = (r, gens)
    return d


# =============================================================================
#  Plan d'expériences
# =============================================================================
class Plan:
    """Un plan : colonnes (ordre d'exécution), facteurs, réponses saisies, informations de construction."""

    def __init__(self, famille, facteurs, cols, meta, titre="", lignes=None, tables=None):
        self.famille = famille
        self.facteurs = facteurs                  # liste de dict (nom, type, bas, haut | niveaux)
        self.cols = cols                          # nom de colonne -> liste de valeurs
        self.meta = meta or {}
        self.titre = titre
        self.lignes = list(lignes or [])
        self.tables = tables or {}                # tableaux descriptifs (alias, affectation des colonnes)
        self.reponses = []

    @property
    def n(self):
        return len(next(iter(self.cols.values()))) if self.cols else 0

    @property
    def noms_facteurs(self):
        return [f["nom"] for f in self.facteurs]

    def ordre_colonnes(self):
        return [c for c in SYSTEME if c in self.cols] + self.noms_facteurs + self.reponses

    def nom_reponse_libre(self, base="Y"):
        i = len(self.reponses) + 1
        while f"{base}{i}" in self.cols:
            i += 1
        return f"{base}{i}"

    def verifier_nom_reponse(self, nom):
        nom = (nom or "").strip()
        if not nom:
            raise ErreurDOE("Le nom de la réponse est vide.")
        if nom.lower() in RESERVES or nom in self.noms_facteurs:
            raise ErreurDOE("Ce nom est déjà utilisé par une colonne du plan.")
        if nom in self.reponses:
            raise ErreurDOE("Il existe déjà une réponse de ce nom.")
        if any(c in nom for c in ',;"\n\t'):
            raise ErreurDOE("Le nom d'une réponse ne peut contenir ni virgule, ni point-virgule, ni guillemet.")
        return nom

    def ajouter_reponse(self, nom, valeurs=None):
        nom = self.verifier_nom_reponse(nom)
        self.cols[nom] = list(valeurs) if valeurs is not None else [None] * self.n
        self.reponses.append(nom)
        return nom

    def supprimer_reponse(self, nom):
        if nom in self.reponses:
            self.reponses.remove(nom)
            del self.cols[nom]

    def renommer_reponse(self, ancien, nouveau):
        if ancien == nouveau:
            return
        nouveau = self.verifier_nom_reponse(nouveau)
        self.cols = {(nouveau if c == ancien else c): v for c, v in self.cols.items()}
        self.reponses = [nouveau if r == ancien else r for r in self.reponses]

    def nb_renseignes(self, nom):
        return sum(1 for v in self.cols.get(nom, []) if v is not None)

    def meta_r(self):
        return {**self.meta, "famille": self.famille, "facteurs": self.facteurs, "reponses": list(self.reponses)}

    def ecrire_csv_r(self, chemin):
        cols = self.ordre_colonnes()
        with open(chemin, "w", encoding="utf-8", newline="") as f:
            w = csv.writer(f)
            w.writerow(cols)
            for i in range(self.n):
                w.writerow(["" if self.cols[c][i] is None else repr(self.cols[c][i]) if isinstance(self.cols[c][i], float) else self.cols[c][i] for c in cols])

    def exporter_csv(self, chemin):
        """CSV pour un tableur (point-virgule comme séparateur de colonnes, point décimal, UTF-8 avec marque) : un nombre décimal ne contient
        ainsi jamais le séparateur, ce qui évite de décaler les colonnes à l'ouverture."""
        cols = self.ordre_colonnes()
        with open(chemin, "w", encoding="utf-8-sig", newline="") as f:
            w = csv.writer(f, delimiter=";")
            w.writerow(cols)
            for i in range(self.n):
                w.writerow(["" if self.cols[c][i] is None else (fmt_export(self.cols[c][i])) for c in cols])
            for ligne in (self.ligne_interactions(), self.ligne_difficultes()):
                if ligne:
                    w.writerow([ligne])

    def ligne_interactions(self):
        """« # Interactions : A × B, C × D » pour un plan de Taguchi avec interactions (relue à l'import pour retrouver les interactions)."""
        if self.famille != "taguchi":
            return ""
        noms = self.noms_facteurs
        paires = []
        for it in (self.meta or {}).get("interactions") or []:
            f = it.get("facteurs") if isinstance(it, dict) else None
            if f and len(f) == 2 and all(1 <= int(x) <= len(noms) for x in f):
                paires.append(f"{noms[int(f[0]) - 1]} × {noms[int(f[1]) - 1]}")
        return "# Interactions : " + ", ".join(paires) if paires else ""

    def ligne_difficultes(self):
        """« # Difficulté : A=Difficile, B=Moyen » pour un plan de Taguchi dont certains facteurs sont plus difficiles à changer que d'autres
        (relue à l'import ; les facteurs faciles ne sont pas listés)."""
        if self.famille != "taguchi":
            return ""
        noms_dif = {c: l for l, c in DIFFICULTES}
        morceaux = [f"{f['nom']}={noms_dif[int(f.get('difficulte') or 1)]}" for f in self.facteurs
                    if isinstance(f, dict) and int(f.get("difficulte") or 1) in noms_dif and int(f.get("difficulte") or 1) > 1]
        return "# Difficulté : " + ", ".join(morceaux) if morceaux else ""

    def vers_dict(self):
        return {"famille": self.famille, "facteurs": self.facteurs, "cols": self.cols, "meta": self.meta, "titre": self.titre,
                "lignes": self.lignes, "tables": self.tables, "reponses": self.reponses}

    @staticmethod
    def depuis_dict(d):
        if not isinstance(d, dict) or not isinstance(d.get("cols"), dict) or not isinstance(d.get("facteurs"), list):
            raise ErreurDOE("Plan invalide dans le projet.")
        cols = {str(k): list(v) for k, v in d["cols"].items()}
        longueurs = {len(v) for v in cols.values()}
        if len(longueurs) > 1:
            raise ErreurDOE("Plan invalide dans le projet (colonnes de longueurs différentes).")
        p = Plan(str(d.get("famille", "")), d["facteurs"], cols, d.get("meta") or {}, str(d.get("titre", "")), d.get("lignes"), d.get("tables"))
        p.reponses = [r for r in d.get("reponses", []) if r in cols]
        return p


def fmt_export(v):
    return repr(v) if isinstance(v, float) else str(v)


def convertir_reponse(texte):
    """Texte saisi -> float ou None (vide)."""
    t = str(texte).strip().replace(" ", "").replace(" ", "")
    if t == "" or t.lower() in ("na", "nan", "n/a", "—", "-"):
        return None
    try:
        v = float(t.replace(",", "."))
    except ValueError:
        raise ErreurDOE(f"« {texte} » n'est pas un nombre.")
    if math.isnan(v) or math.isinf(v):
        raise ErreurDOE(f"« {texte} » n'est pas un nombre valide.")
    return v


def lire_tableau_texte(texte):
    """Texte collé ou fichier -> (noms ou None, lignes de nombres). Séparateurs : tabulation, point-virgule, espace, virgule."""
    lignes = [l for l in texte.replace("\r", "").split("\n") if l.strip()]
    if not lignes:
        raise ErreurDOE("Aucune donnée.")
    premiere = lignes[0]
    if "\t" in premiere:
        sep = "\t"
    elif ";" in premiere:
        sep = ";"
    elif "," in premiere and "." in premiere:
        sep = ","                                  # virgule séparatrice, point décimal
    else:
        sep = None                                 # espaces ; la virgule est alors la décimale

    def decouper(l):
        if sep:
            return [c.strip() for c in l.split(sep)]
        return l.split()
    rangees = [decouper(l) for l in lignes]
    larg = max(len(r) for r in rangees)
    rangees = [r + [""] * (larg - len(r)) for r in rangees]
    entete = None
    try:
        for c in rangees[0]:
            if c.strip():
                convertir_reponse(c)
    except ErreurDOE:
        entete = [c.strip() for c in rangees[0]]
        rangees = rangees[1:]
    vals = []
    for r in rangees:
        vals.append([convertir_reponse(c) for c in r])
    if not vals:
        raise ErreurDOE("Aucune valeur numérique.")
    return entete, vals


# =============================================================================
#  Copie vers Writer et Calc ; import d'un plan exporté (CSV) et complété
# =============================================================================
def cellule_tableur(v):
    """Cellule pour un tableur français : nombres à pleine précision, virgule décimale, case vide si absent."""
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return ""
    if isinstance(v, bool):
        return "oui" if v else "non"
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return str(int(v)) if v == int(v) and abs(v) < 1e15 else repr(v).replace(".", ",")
    return " ".join(str(v).split())


def tableau_tsv(cols, rows, entetes=None):
    """Tableau séparé par des tabulations (collage direct dans Calc)."""
    lignes = ["\t".join(" ".join(str(c).split()) for c in (entetes or cols))]
    lignes += ["\t".join(cellule_tableur(v) for v in r) for r in rows]
    return "\n".join(lignes)


def tableau_html(cols, rows, entetes=None, libre=False):
    """Tableau HTML à bordures (collage dans Writer : tableau)."""
    esc = html.escape
    ent = entetes or [str(c) if libre else libelle(c) for c in cols]
    out = ['<table border="1" cellspacing="0" cellpadding="3" style="border-collapse:collapse">',
           "<tr>" + "".join(f"<th>{esc(str(c))}</th>" for c in ent) + "</tr>"]
    for r in rows:
        out.append("<tr>" + "".join(f'<td align="{"left" if j == 0 else "right"}">{esc(fmt_cellule(c, v, libre))}</td>'
                                    for j, (c, v) in enumerate(zip(cols, r))) + "</tr>")
    out.append("</table>")
    return "\n".join(out)


def document_html(corps):
    return ('<html><head><meta charset="utf-8"></head><body style="font-family:sans-serif">\n' + corps + "\n</body></html>")


def _copier_html_windows(root, texte, contenu_html):
    """Presse-papiers Windows : format « HTML Format » (Writer, Word, LibreOffice reçoivent des tableaux) + texte brut. True si réussi."""
    try:
        import ctypes
        from ctypes import wintypes
        u32, k32 = ctypes.windll.user32, ctypes.windll.kernel32
        u32.OpenClipboard.argtypes = [wintypes.HWND]
        u32.OpenClipboard.restype = wintypes.BOOL
        u32.RegisterClipboardFormatW.argtypes = [wintypes.LPCWSTR]
        u32.RegisterClipboardFormatW.restype = wintypes.UINT
        u32.SetClipboardData.argtypes = [wintypes.UINT, wintypes.HANDLE]
        u32.SetClipboardData.restype = wintypes.HANDLE
        k32.GlobalAlloc.argtypes = [wintypes.UINT, ctypes.c_size_t]
        k32.GlobalAlloc.restype = wintypes.HGLOBAL
        k32.GlobalLock.argtypes = [wintypes.HGLOBAL]
        k32.GlobalLock.restype = ctypes.c_void_p
        k32.GlobalUnlock.argtypes = [wintypes.HGLOBAL]

        corps = contenu_html
        if "<body" in corps:
            debut_frag = corps.index(">", corps.index("<body")) + 1
            fin_frag = corps.rindex("</body>") if "</body>" in corps else len(corps)
            corps = corps[debut_frag:fin_frag]
        entete = ("Version:0.9\r\nStartHTML:{:010d}\r\nEndHTML:{:010d}\r\nStartFragment:{:010d}\r\nEndFragment:{:010d}\r\n")
        pre = "<html><body>\r\n<!--StartFragment-->"
        post = "<!--EndFragment-->\r\n</body></html>"
        n_ent = len(entete.format(0, 0, 0, 0).encode("ascii"))
        b_pre, b_corps, b_post = pre.encode("utf-8"), corps.encode("utf-8"), post.encode("utf-8")
        sh = n_ent
        sf = sh + len(b_pre)
        ef = sf + len(b_corps)
        eh = ef + len(b_post)
        donnees = entete.format(sh, eh, sf, ef).encode("ascii") + b_pre + b_corps + b_post + b"\0"

        def global_(octets, ):
            h = k32.GlobalAlloc(0x0002, len(octets))          # GMEM_MOVEABLE
            p = k32.GlobalLock(h)
            ctypes.memmove(p, octets, len(octets))
            k32.GlobalUnlock(h)
            return h

        fmt_html = u32.RegisterClipboardFormatW("HTML Format")
        brut = (texte + "\r\n").replace("\r\n", "\n").replace("\n", "\r\n").encode("utf-16-le") + b"\0\0"
        ouvert = False
        for _ in range(10):                                    # le presse-papiers peut être occupé un instant
            if u32.OpenClipboard(None):
                ouvert = True
                break
            time.sleep(0.05)
        if not ouvert:
            return False
        try:
            u32.EmptyClipboard()
            u32.SetClipboardData(fmt_html, global_(donnees))
            u32.SetClipboardData(13, global_(brut))            # CF_UNICODETEXT
        finally:
            u32.CloseClipboard()
        return True
    except Exception:
        return False


def copier_presse_papiers(root, texte, contenu_html=None):
    """Copie dans le presse-papiers : en HTML si possible (xclip ou wl-copy : Writer reçoit des tableaux), sinon en texte.
    Retourne « html » ou « texte »."""
    if contenu_html is not None and EST_WINDOWS:
        if _copier_html_windows(root, texte, contenu_html):
            return "html"
    elif contenu_html is not None:
        wayland = os.environ.get("XDG_SESSION_TYPE", "").lower() == "wayland"
        outils = [["wl-copy", "--type", "text/html"], ["xclip", "-selection", "clipboard", "-t", "text/html"]]
        if not wayland:
            outils.reverse()
        for cmd in outils:
            if shutil.which(cmd[0]):
                try:
                    pr = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
                    pr.stdin.write(contenu_html.encode("utf-8"))
                    pr.stdin.close()
                    time.sleep(0.15)
                    if pr.poll() in (None, 0):
                        return "html"
                except Exception:
                    pass
    root.clipboard_clear()
    root.clipboard_append(texte + "\n")
    root.update()                          # le contenu reste disponible après la fermeture éventuelle de la fenêtre
    return "texte"


def _entete_csv(texte):
    texte = texte.replace("\ufeff", "").replace("\r", "")
    lignes = [l for l in texte.split("\n") if l.strip() and not l.lstrip().startswith("#")]      # lignes de commentaire (#) ignorées
    return texte, lignes


def interactions_du_texte(texte):
    """Interactions d'un plan de Taguchi mémorisées dans la ligne « # Interactions : A × B, C × D » d'un plan exporté
    -> liste de paires de noms de facteurs (liste vide s'il n'y en a pas)."""
    paires = []
    for l in texte.replace("\ufeff", "").replace("\r", "").split("\n"):
        m = re.match(r'^\s*"?#\s*interactions\s*:\s*(.*)$', l, re.IGNORECASE)
        if not m:
            continue
        for morceau in m.group(1).strip().strip('";\t ').split(","):
            noms = [s.strip().strip('"') for s in re.split(r"\s*×\s*", morceau)]
            if len(noms) == 2 and all(noms) and tuple(noms) not in paires:
                paires.append((noms[0], noms[1]))
    return paires


def difficultes_du_texte(texte):
    """Difficulté de changement des facteurs d'un plan de Taguchi exporté (ligne « # Difficulté : A=Difficile, B=Moyen ») -> {nom: 1, 2 ou 3}."""
    codes = {l.lower(): c for l, c in DIFFICULTES}
    res = {}
    for l in texte.replace("\ufeff", "").replace("\r", "").split("\n"):
        m = re.match(r'^\s*"?#\s*difficult[ée]\s*:\s*(.*)$', l, re.IGNORECASE)
        if not m:
            continue
        for morceau in m.group(1).strip().strip('";\t ').split(","):
            if "=" in morceau:
                nom, niv = morceau.rsplit("=", 1)
                c = codes.get(niv.strip().strip('"').lower())
                if c and nom.strip().strip('"'):
                    res[nom.strip().strip('"')] = c
    return res


def _separateur_csv(ligne):
    for sep in ("\t", ";"):
        if sep in ligne:
            return sep
    return "," if "," in ligne else None


def lire_csv_brut(texte):
    """Texte CSV (tabulation, point-virgule, virgule ou espaces) -> (noms de colonnes, lignes de cellules texte)."""
    texte, lignes = _entete_csv(texte)
    if not lignes:
        raise ErreurDOE("Aucune donnée.")
    sep = _separateur_csv(lignes[0])
    if sep is None:
        rangees = [l.split() for l in lignes]
    else:
        rangees = [[c.strip() for c in r] for r in csv.reader(lignes, delimiter=sep)]
    larg = max(len(r) for r in rangees)
    rangees = [r + [""] * (larg - len(r)) for r in rangees]
    noms = [c.strip().strip('"') for c in rangees[0]]
    rangees = [r for r in rangees[1:] if any(c.strip() for c in r)]
    return _noms_canoniques(noms, rangees)


# Noms usuels (export d'un autre logiciel, tableur) des colonnes gérées par le programme
_ALIAS_SYSTEME = {"ordrestd": "Ordre_standard", "ordrestandard": "Ordre_standard", "stdorder": "Ordre_standard",
                  "ordessai": "Ordre_essai", "ordreessai": "Ordre_essai", "ordreexecution": "Ordre_essai", "runorder": "Ordre_essai",
                  "bloc": "Bloc", "blocs": "Bloc", "block": "Bloc", "blocks": "Bloc",
                  "typepoint": "Type_point", "typedepoint": "Type_point", "typept": "Type_point", "ptcentr": "Type_point", "ptcentral": "Type_point",
                  "pointcentral": "Type_point", "pointcentraux": "Type_point", "centerpt": "Type_point"}
_ALIAS_CENTRE_01 = {"ptcentr", "ptcentral", "pointcentral", "pointcentraux", "centerpt"}      # colonne 1/0 : 1 = point du plan, 0 = point central


def _cle_nom(nom):
    import unicodedata
    s = unicodedata.normalize("NFKD", nom).encode("ascii", "ignore").decode("ascii").lower()
    return re.sub(r"[^a-z0-9]", "", s)


def _noms_canoniques(noms, rangees):
    """Remplace les noms usuels des colonnes système (OrdreStd, OrdEssai, Blocs, PtCentr…) par ceux du programme ; une colonne 1/0 de
    points centraux devient « Cube » / « Centre »."""
    res, pris = list(noms), {n.lower() for n in noms if n}
    for j, n in enumerate(noms):
        cle = _cle_nom(n) if n else ""
        cible = _ALIAS_SYSTEME.get(cle)
        if not cible or n == cible or cible.lower() in pris - {n.lower()}:
            continue
        if cle == "typept":                       # codes d'un plan de surface ou de mélange : 1 = point du plan, 0 = centre, −1 = point axial
            vals = {r[j].strip() for r in rangees}
            if not vals <= {"0", "1", "-1", "−1"}:
                continue
            for r in rangees:
                r[j] = {"1": "Cube", "0": "Centre"}.get(r[j].strip(), "Axial")
        elif cle in _ALIAS_CENTRE_01:
            vals = {r[j].strip() for r in rangees}
            if not vals <= {"0", "1"}:
                continue
            for r in rangees:
                r[j] = "Cube" if r[j].strip() == "1" else "Centre"
        res[j] = cible
        pris.add(cible.lower())
    return res, rangees


class ErreurPlanDifferent(ErreurDOE):
    """Le fichier décrit un autre plan que celui affiché (autres facteurs, autres essais) : remplacement possible."""


def facteurs_du_fichier(noms, rangees):
    """Noms des colonnes de facteurs d'un fichier (colonnes placées après les colonnes système, à peu de valeurs différentes)."""
    systeme = {c.lower() for c in SYSTEME}
    res, n = [], len(rangees)
    for j, nom in enumerate(noms):
        if not nom or nom.lower() in systeme:
            continue
        if any(r[j].strip() == "" for r in rangees) or len({r[j].strip() for r in rangees}) > max(3, n // 2):
            break
        res.append(nom)
    return res


def ressemble_plan_exporte(p, texte):
    """Vrai si le texte est un tableau avec une ligne de noms contenant des colonnes du plan (ordres, type de point, facteurs)."""
    try:
        noms, _ = lire_csv_brut(texte)
    except ErreurDOE:
        return False
    connus = {c.lower() for c in SYSTEME} | {f.lower() for f in p.noms_facteurs}
    texteux = []
    for c in noms:
        try:
            convertir_reponse(c)
            texteux.append(False)
        except ErreurDOE:
            texteux.append(True)
    return any(n.lower() in connus for n in noms) and any(texteux)


def _egal_plan(a, b):
    try:
        fa, fb = convertir_reponse(a), (b if isinstance(b, (int, float)) else convertir_reponse(b))
        if fa is None or fb is None:
            return str(a).strip() == str(b).strip()
        return abs(fa - fb) <= 1e-3 * max(1.0, abs(fb))
    except ErreurDOE:
        return str(a).strip().lower() == str(b).strip().lower()


def plan_depuis_csv(famille, noms_facteurs, texte):
    """Reconstruit un plan à partir d'un plan exporté (CSV), sans régénération : les facteurs sont ceux dont les noms sont donnés
    (quantitatifs si toutes leurs valeurs sont numériques, qualitatifs sinon). Les réponses sont ensuite importées par importer_plan_csv."""
    noms, rangees = lire_csv_brut(texte)
    if not rangees:
        raise ErreurDOE("Le fichier ne contient aucune ligne de données.")
    bas = {n.lower(): j for j, n in enumerate(noms) if n}
    systeme = {c.lower() for c in SYSTEME}
    if famille == "melange":
        noms_facteurs = composants_du_fichier(noms, rangees, noms_facteurs)
    elif not noms_facteurs or any(f.lower() not in bas for f in noms_facteurs):
        # noms du formulaire absents du fichier : facteurs = colonnes de tête (après les colonnes système) qui prennent peu de valeurs
        # différentes ; la première colonne presque toujours différente (mesures) et les suivantes sont des réponses
        noms_facteurs = []
        n = len(rangees)
        for j, nom in enumerate(noms):
            if not nom or nom.lower() in systeme:
                continue
            distinctes = len({r[j].strip() for r in rangees})
            if any(r[j].strip() == "" for r in rangees) or distinctes > max(3, n // 2):
                break
            noms_facteurs.append(nom)
        if len(noms_facteurs) < 2:
            raise ErreurDOE("Impossible de reconnaître les facteurs du fichier (au moins 2 colonnes de facteurs, placées avant les colonnes de réponses). "
                            "Saisir les noms des facteurs dans le tableau « Facteurs » puis recommencer.")
    cols, facteurs = {}, []
    for c in SYSTEME:
        if c.lower() in bas:
            j = bas[c.lower()]
            try:
                cols[c] = [r[j] if c == "Type_point" else int(float(r[j].replace(",", "."))) for r in rangees]
            except ValueError:
                raise ErreurDOE(f"La colonne {c} du fichier contient une valeur non numérique.")
    for f in noms_facteurs:
        j = bas[f.lower()]
        cel = [r[j].strip() for r in rangees]
        if any(c == "" for c in cel):
            raise ErreurDOE(f"La colonne « {f} » du fichier contient des cellules vides.")
        try:
            vals = [float(c.replace(",", ".")) for c in cel]
            cols[f] = vals
            # plan de surface avec points axiaux : le domaine (niveaux −1 / +1) est celui des points du plan, pas celui des points axiaux
            axiaux = [i for i, t in enumerate(cols.get("Type_point", [])) if str(t).strip().lower() == "axial"]
            hors = [v for i, v in enumerate(vals) if i not in set(axiaux)] if axiaux and famille == "surface" else vals
            facteurs.append({"nom": f, "type": "num", "bas": min(hors or vals), "haut": max(hors or vals)})
        except ValueError:
            cols[f] = cel
            facteurs.append({"nom": f, "type": "cat", "niveaux": list(dict.fromkeys(cel))})
    if "Ordre_essai" not in cols:
        cols = {"Ordre_essai": list(range(1, len(rangees) + 1)), **cols}
    if "Ordre_standard" not in cols:
        cols["Ordre_standard"] = list(range(1, len(rangees) + 1))
    meta = {}
    if famille == "taguchi":
        # chaque facteur est qualitatif : ses niveaux sont ceux du fichier (ordre croissant si numériques, ordre alphabétique sinon, comme Minitab)
        for f in facteurs:
            if f.get("type") == "num":
                texte_f = list(dict.fromkeys(c.strip() for c in (r[bas[f["nom"].lower()]] for r in rangees)))
                texte_f.sort(key=lambda s: float(s.replace(",", ".")))
                cols[f["nom"]] = [r[bas[f["nom"].lower()]].strip() for r in rangees]
                nom_f = f["nom"]
                f.clear()
                f.update({"nom": nom_f, "niveaux": texte_f})
            else:
                f.pop("type", None)
                f["niveaux"] = sorted(f["niveaux"], key=lambda s: [int(t) if t.isdigit() else t.lower() for t in re.split(r"(\d+)", s)])
        if any(len(f["niveaux"]) < 2 for f in facteurs):
            raise ErreurDOE("Un facteur du fichier ne prend qu'un seul niveau : ce n'est pas un plan de Taguchi.")
        meta = {"famille": "taguchi", "tableau": "L" + str(len(rangees)), "colonnes": list(range(1, len(facteurs) + 1)),
                "fictif": [False] * len(facteurs), "interactions": [], "niveaux": [f["niveaux"] for f in facteurs], "reconstruit": True}
    if famille == "melange":
        meta = {"famille": "melange", "type_plan": "importé", "bornes_bas": [f["bas"] for f in facteurs], "bornes_haut": [f["haut"] for f in facteurs]}
    multi = detecter_multiniveaux(cols, facteurs, len(rangees)) if famille == "factoriel" else None
    if multi:
        for f, m in zip(facteurs, multi):
            if m == 3:
                f["nb_niveaux"] = 3
        meta = {"niveaux": 3, "resolution": "complet", "nb_niveaux": multi}
    return Plan(famille, facteurs, cols, meta, "Plan reconstruit depuis un fichier importé", ["Plan reconstruit à partir d'un CSV (construction d'origine inconnue)."])


def composants_du_fichier(noms, rangees, noms_formulaire=None):
    """Composants d'un plan de mélange lu dans un fichier : colonnes numériques consécutives (après les colonnes du plan) dont la somme
    vaut 1 sur chaque ligne. Les noms du formulaire sont utilisés s'ils figurent tous dans le fichier."""
    bas = {n.lower(): j for j, n in enumerate(noms) if n}
    if noms_formulaire and all(f.lower() in bas for f in noms_formulaire):
        return list(noms_formulaire)
    systeme = {c.lower() for c in SYSTEME}
    candidates = [j for j, n in enumerate(noms) if n and n.lower() not in systeme]

    def nombre(c):
        try:
            return float(c.strip().replace(",", "."))
        except ValueError:
            return None
    for debut in range(len(candidates)):
        somme = [0.0] * len(rangees)
        for k in range(debut, len(candidates)):
            col = [nombre(r[candidates[k]]) for r in rangees]
            if any(v is None or v < 0 for v in col):
                break
            somme = [s + v for s, v in zip(somme, col)]
            if k > debut and all(abs(s - 1) < 1e-6 for s in somme):
                return [noms[candidates[i]] for i in range(debut, k + 1)]
            if any(s > 1 + 1e-6 for s in somme):
                break
    raise ErreurDOE("Impossible de reconnaître les composants du mélange : ils doivent être des colonnes numériques consécutives dont la somme vaut 1 "
                    "sur chaque ligne.")


def detecter_multiniveaux(cols, facteurs, n):
    """Nombre de niveaux par facteur si les lignes forment exactement un plan complet à 2 et 3 niveaux (facteurs à 3 niveaux quantitatifs,
    milieu = centre du domaine ; facteurs qualitatifs à 2 niveaux admis), sinon None."""
    if not facteurs:
        return None

    def cle(v):
        return str(v) if isinstance(v, str) else round(float(v), 9)
    niv = []
    for f in facteurs:
        qual = f.get("type") == "cat" or "niveaux" in f
        vals = sorted({cle(v) for v in cols[f["nom"]]}, key=str) if qual else sorted({cle(v) for v in cols[f["nom"]]})
        if qual and len(vals) != 2:
            return None
        if len(vals) not in (2, 3):
            return None
        if not qual and len(vals) == 3 and abs(vals[1] - (vals[0] + vals[2]) / 2) > 1e-6 * max(1.0, abs(vals[2] - vals[0])):
            return None
        niv.append(len(vals))
    if 3 not in niv:
        return None
    combos = {}
    for i in range(n):
        k = tuple(cle(cols[f["nom"]][i]) for f in facteurs)
        combos[k] = combos.get(k, 0) + 1
    total = 1
    for m in niv:
        total *= m
    return niv if len(combos) == total else None


def options_deduites(p):
    """Options de construction retrouvées à partir d'un plan reconstruit : répétitions, points centraux, plan complet ou fractionnaire,
    ordre aléatoire. Retourne un dict (clés absentes si non déterminables)."""
    n = p.n
    noms = p.noms_facteurs
    d = {}
    multi = detecter_multiniveaux(p.cols, p.facteurs, n) if p.famille == "factoriel" else None
    if multi:
        comptes = {}
        for i in range(n):
            cle = tuple(p.cols[f][i] for f in noms)
            comptes[cle] = comptes.get(cle, 0) + 1
        d.update({"multi": True, "rep": min(comptes.values()), "centres": 0, "complet": True})
        if "Bloc" in p.cols:
            try:
                d["blocs"] = len({int(v) for v in p.cols["Bloc"]})
            except (TypeError, ValueError):
                pass
        if "Ordre_essai" in p.cols and "Ordre_standard" in p.cols:
            d["aleatoire"] = list(p.cols["Ordre_essai"]) != list(p.cols["Ordre_standard"])
        return d
    tp = [str(v).lower() for v in p.cols.get("Type_point", [""] * n)]
    centre = [("cent" in t or "center" in t) for t in tp]
    nc = sum(centre)
    reste = [i for i in range(n) if not centre[i]]
    comptes = {}
    for i in reste:
        cle = tuple(p.cols[f][i] for f in noms)
        comptes[cle] = comptes.get(cle, 0) + 1
    if comptes:
        rep = min(comptes.values())
        d["rep"] = rep
        d["centres"] = nc // rep if rep and nc % rep == 0 else nc
        niveaux = [len({p.cols[f][i] for i in reste}) for f in noms]
        complet = 1
        for k in niveaux:
            complet *= k
        d["complet"] = len(comptes) >= complet
    if "Bloc" in p.cols:
        try:
            d["blocs"] = len({int(v) for v in p.cols["Bloc"]})
        except (TypeError, ValueError):
            pass
    if "Ordre_essai" in p.cols and "Ordre_standard" in p.cols:
        d["aleatoire"] = list(p.cols["Ordre_essai"]) != list(p.cols["Ordre_standard"])
    return d


def importer_plan_csv(p, texte):
    """Réintègre dans le plan p un plan exporté (CSV) puis complété : les lignes sont rattachées aux essais par l'ordre standard
    (ou l'ordre d'exécution), la concordance des facteurs est contrôlée, et chaque colonne renseignée qui n'est ni une colonne du plan
    ni un facteur devient (ou remplace) une réponse. Retourne (noms des réponses importées, remarques)."""
    noms, rangees = lire_csv_brut(texte)
    if len(set(n.lower() for n in noms if n)) != len([n for n in noms if n]):
        raise ErreurDOE("Le fichier contient 2 colonnes de même nom.")
    bas = {n.lower(): j for j, n in enumerate(noms)}
    if any(f.lower() not in bas for f in p.noms_facteurs) and (any(c.lower() in bas for c in SYSTEME) or any(f.lower() in bas for f in p.noms_facteurs)):
        ff = facteurs_du_fichier(noms, rangees)
        if len(ff) >= 2:
            raise ErreurPlanDifferent("Les facteurs du fichier (" + ", ".join(ff) + ") ne sont pas ceux du plan actuel (" + ", ".join(p.noms_facteurs) + ").")
    if len(rangees) != p.n:
        raise ErreurPlanDifferent(f"Le plan actuel compte {p.n} essais, mais le fichier contient {len(rangees)} ligne(s) de données.")
    remarques = []
    cible = None
    for cle, rempl in (("ordre_standard", "Ordre_standard"), ("ordre_essai", "Ordre_essai")):
        if cle in bas and rempl in p.cols:
            try:
                cles = [int(float(r[bas[cle]].replace(",", "."))) for r in rangees]
            except ValueError:
                raise ErreurDOE(f"La colonne {rempl} du fichier contient une valeur non numérique.")
            pos = {int(float(v)): i for i, v in enumerate(p.cols[rempl])}
            if sorted(cles) != sorted(pos):
                raise ErreurPlanDifferent(f"La colonne {rempl} du fichier ne correspond pas à celle du plan actuel : le fichier vient d'un autre plan.")
            cible = [pos[c] for c in cles]
            if rempl == "Ordre_standard" and "ordre_essai" in bas and "Ordre_essai" in p.cols:
                try:
                    if any(int(float(r[bas["ordre_essai"]].replace(",", "."))) != int(p.cols["Ordre_essai"][cible[k]]) for k, r in enumerate(rangees)):
                        remarques.append("L'ordre d'exécution diffère de celui du plan : les lignes ont été rattachées par ordre standard.")
                except ValueError:
                    pass
            break
    if cible is None:
        cible = list(range(p.n))
        remarques.append("Pas de colonne d'ordre dans le fichier : les lignes ont été rattachées aux essais dans l'ordre d'exécution du plan.")
    # concordance des facteurs
    ecarts = []
    for f in p.noms_facteurs:
        if f.lower() in bas:
            j = bas[f.lower()]
            for k, r in enumerate(rangees):
                if not _egal_plan(r[j], p.cols[f][cible[k]]):
                    ecarts.append((k + 2, f, r[j], p.cols[f][cible[k]]))
    if ecarts:
        ex = " ; ".join(f"ligne {l} : {f} = {a} dans le fichier, {fmt_nombre(b) if isinstance(b, float) else b} dans le plan" for l, f, a, b in ecarts[:3])
        raise ErreurPlanDifferent(f"Le fichier ne correspond pas au plan actuel ({len(ecarts)} écart(s) sur les facteurs) : {ex}.")
    systeme = {c.lower() for c in SYSTEME}
    facteurs = {f.lower() for f in p.noms_facteurs}
    nouveaux = {}
    for j, nom in enumerate(noms):
        if not nom or nom.lower() in systeme or nom.lower() in facteurs:
            continue
        cellules = [r[j] for r in rangees]
        if not any(c.strip() for c in cellules):
            remarques.append(f"Colonne « {nom} » vide : ignorée.")
            continue
        existante = nom in p.reponses
        vals = []
        try:
            for k, c in enumerate(cellules):
                vals.append(convertir_reponse(c))
        except ErreurDOE as e:
            if existante:
                raise ErreurDOE(f"Colonne « {nom} », ligne {k + 2} : {e}")
            remarques.append(f"Colonne « {nom} » ignorée (valeurs non numériques, ligne {k + 2}).")
            continue
        nouveaux[nom] = vals
    if not nouveaux:
        raise ErreurDOE("Aucune colonne de réponse renseignée dans le fichier (colonne de mesures numériques, avec un nom, à côté des facteurs).")
    for nom in nouveaux:
        if nom not in p.reponses:
            p.verifier_nom_reponse(nom)
    for nom, vals in nouveaux.items():
        if nom not in p.cols:
            p.ajouter_reponse(nom)
        col = p.cols[nom]
        for k, i in enumerate(cible):
            col[i] = vals[k]
    return list(nouveaux), remarques


# =============================================================================
#  Résultats de R
# =============================================================================
def integrer_reponses(p, texte, ordre_standard):
    """Intègre dans le plan p des réponses collées (colonnes, nom en première ligne facultatif) ; retourne le nombre de colonnes."""
    if ressemble_plan_exporte(p, texte):             # plan exporté puis complété : rattachement par ordre standard, facteurs contrôlés
        noms, _ = importer_plan_csv(p, texte)
        return len(noms)
    entete, vals = lire_tableau_texte(texte)
    if len(vals) != p.n:
        raise ErreurDOE(f"Le plan compte {p.n} essais, mais {len(vals)} ligne(s) de valeurs ont été fournies.")
    ncol = max(len(r) for r in vals)
    if entete:
        noms = [(entete[j] if j < len(entete) and entete[j] else None) for j in range(ncol)]
    else:
        noms = [p.reponses[j] if j < len(p.reponses) else None for j in range(ncol)]
    # indice du plan pour chaque ligne fournie
    if ordre_standard:
        pos = {int(s): i for i, s in enumerate(p.cols["Ordre_standard"])}
        cible = [pos.get(r + 1) for r in range(p.n)]
        if None in cible:
            raise ErreurDOE("L'ordre standard du plan est incomplet.")
    else:
        cible = list(range(p.n))
    existant = set(p.reponses)
    nouveaux = []
    for j in range(ncol):
        nom = noms[j] or p.nom_reponse_libre()
        if nom not in existant and nom not in nouveaux:
            p.verifier_nom_reponse(nom)
        noms[j] = nom
        nouveaux.append(nom)
    for j, nom in enumerate(noms):
        if nom not in p.cols:
            p.ajouter_reponse(nom)
        col = p.cols[nom]
        for r, i in enumerate(cible):
            col[i] = vals[r][j] if j < len(vals[r]) else None
    return ncol


class Resultat:
    """Résultat d'une analyse R : titre, lignes de texte, tableaux, figures PNG, remarques."""

    def __init__(self, brut, dossier):
        self.brut = brut
        self.dossier = Path(dossier)
        self.commande = brut.get("commande", "")
        self.titre = str(brut.get("titre", ""))
        self.conclusion = str(brut.get("conclusion") or "")
        self.lignes = [str(x) for x in _liste(brut.get("lignes"))]
        self.avertissements = [str(x) for x in _liste(brut.get("avertissements"))]
        self.optimum = brut.get("optimum") if isinstance(brut.get("optimum"), dict) else None
        self.figures = [self.dossier / str(f) for f in _liste(brut.get("figures"))
                        if Path(str(f)).name == str(f) and (self.dossier / str(f)).is_file()]
        self.tables = {}
        self.libres = {str(x) for x in _liste(brut.get("tables_libres"))}
        tabs = brut.get("tables")
        if isinstance(tabs, dict):
            for nom, t in tabs.items():
                if not isinstance(t, dict) or not t:
                    continue
                cols = list(t.keys())
                vals = [_cellules(t[c]) for c in cols]
                self.tables[nom] = (cols, [list(r) for r in zip(*vals)])

    def texte(self, titres=True):
        parts = []
        if titres and self.titre:
            parts.append(self.titre + "\n" + "=" * len(self.titre))
        if self.lignes:
            parts.append("\n".join(self.lignes))
        for nom, (cols, rows) in self.tables.items():
            parts.append(libelle(nom) + "\n" + table_texte(cols, rows, libre=nom in self.libres))
        if self.avertissements:
            parts.append("\n".join("Remarque : " + a for a in self.avertissements))
        return "\n\n".join(parts)

    def tableaux_tableur(self):
        """Tous les tableaux du résultat, séparés par des tabulations (collage dans Calc)."""
        blocs = []
        for nom, (cols, rows) in self.tables.items():
            lib = nom in self.libres
            blocs.append(libelle(nom) + "\n" + tableau_tsv(cols, rows, [str(c) if lib else libelle(c) for c in cols]))
        return "\n\n".join(blocs)

    def html(self):
        """Résultat en HTML : titre, lignes, tableaux, remarques (collage dans Writer)."""
        esc = html.escape
        out = []
        if self.titre:
            out.append(f"<h2>{esc(self.titre)}</h2>")
        out += [f"<p>{esc(l)}</p>" if l.strip() else "" for l in self.lignes]
        for nom, (cols, rows) in self.tables.items():
            out.append(f"<h3>{esc(libelle(nom))}</h3>")
            out.append(tableau_html(cols, rows, libre=nom in self.libres))
        out += [f"<p><i>Remarque : {esc(a)}</i></p>" for a in self.avertissements]
        return document_html("\n".join(out))

    def liberer(self):
        shutil.rmtree(self.dossier, ignore_errors=True)


_dossiers_temp = []


@atexit.register
def _nettoyer_temp():
    for d in _dossiers_temp:
        shutil.rmtree(d, ignore_errors=True)


def _version_r(chemin):
    """Numéro de version d'un dossier R-x.y.z, sous forme de tuple (pour trier)."""
    return tuple(int(n) for n in re.findall(r"\d+", chemin.parent.parent.name)) if chemin.parent.parent.name.startswith("R-") else (0,)


def trouver_rscript():
    """Chemin de Rscript : R-portable à côté du programme, PATH, puis installations Windows usuelles ; None si absent."""
    if EST_WINDOWS:
        for sous in ("R-portable", "R"):
            for rel in (("bin", "Rscript.exe"), ("bin", "x64", "Rscript.exe")):
                p = DOSSIER.joinpath(sous, *rel)
                if p.is_file():
                    return str(p)
    rs = shutil.which("Rscript")
    if rs:
        return rs
    if EST_WINDOWS:
        trouves = []
        for racine in (os.environ.get("ProgramFiles"), os.environ.get("ProgramFiles(x86)"),
                       os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs")):
            if racine:
                trouves += list(Path(racine).glob("R/R-*/bin/Rscript.exe")) + list(Path(racine).glob("R/R-*/bin/x64/Rscript.exe"))
        if trouves:
            return str(max(trouves, key=lambda c: (_version_r(c), "x64" in c.parts)))
    return None


def message_r_absent():
    if EST_WINDOWS:
        return ("R est introuvable. Installer R pour Windows (cran.r-project.org) puis le package jsonlite (install.packages(\"jsonlite\")), "
                "ou placer un dossier « R-portable » à côté du programme.")
    return "R est introuvable. Installer : sudo apt install -y r-base r-cran-jsonlite"


def options_processus():
    """Arguments de subprocess : lecture en UTF-8 et, sous Windows, pas de fenêtre de console."""
    o = {"encoding": "utf-8", "errors": "replace", "stdin": subprocess.DEVNULL}
    if EST_WINDOWS:
        o["creationflags"] = getattr(subprocess, "CREATE_NO_WINDOW", 0x08000000)
    return o


def ouvrir_fichier(chemin):
    """Ouvre un fichier avec l'application associée du système."""
    if EST_WINDOWS:
        os.startfile(str(chemin))                      # noqa: S606
    elif sys.platform == "darwin":
        subprocess.Popen(["open", str(chemin)])
    else:
        subprocess.Popen(["xdg-open", str(chemin)], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)


def verifier_r():
    rs = trouver_rscript()
    if not rs:
        return False, message_r_absent()
    manquants = [f for f in FICHIERS_R if not (DOSSIER / f).is_file()]
    if manquants:
        return False, "Fichier(s) R manquant(s) dans le dossier du programme : " + ", ".join(manquants)
    try:
        r = subprocess.run([rs, "-e", "library(jsonlite)"], capture_output=True, text=True, timeout=60, **options_processus())
    except Exception as e:
        return False, f"R inutilisable : {e}"
    if r.returncode != 0:
        return False, ("Le package R « jsonlite » est absent. " + ("Dans R : install.packages(\"jsonlite\")" if EST_WINDOWS else "Installer : sudo apt install -y r-cran-jsonlite"))
    return True, "R prêt."


def message_erreur_r(texte):
    """Remplace par un message clair les erreurs R techniques liées aux facteurs qualitatifs."""
    t = texte.lower()
    if "non numérique" in t or "non-numeric" in t or "non numerique" in t:
        return ("Ce calcul ne peut pas traiter un facteur qualitatif (attribut) comme une variable numérique. "
                "Dans les graphiques du modèle, choisir deux facteurs quantitatifs pour les axes et fixer un niveau pour chaque facteur qualitatif. "
                "Si l'erreur persiste, retirer ce facteur du modèle ou utiliser le plan avec des facteurs quantitatifs.\n\n(Détail R : " + texte + ")")
    return texte


def appeler_r(commande, params, plan=None, timeout=240, conserver=True):
    """Lance cli_doe.R ; retourne (dict du résultat, dossier). Le dossier est supprimé si conserver=False."""
    rs = trouver_rscript()
    if not rs:
        raise ErreurDOE(message_r_absent())
    dossier = Path(tempfile.mkdtemp(prefix="doe_"))
    _dossiers_temp.append(dossier)
    try:
        corps = {"commande": commande, **params}
        if plan is not None:
            plan.ecrire_csv_r(dossier / "plan.csv")
            corps["meta"] = plan.meta_r()
        (dossier / "params.json").write_text(json.dumps(corps, ensure_ascii=False), encoding="utf-8")
        env = dict(os.environ) if EST_WINDOWS else dict(os.environ, LC_ALL="C.UTF-8", LANG="C.UTF-8")
        try:
            p = subprocess.run([rs, str(SCRIPT_R), str(dossier)], capture_output=True, text=True, timeout=timeout, env=env, **options_processus())
        except subprocess.TimeoutExpired:
            raise ErreurDOE("Le calcul R a dépassé le délai autorisé.")
        sortie = dossier / "resultat.json"
        if not sortie.is_file():
            detail = (p.stderr or p.stdout or "").strip().splitlines()
            raise ErreurDOE("R n'a produit aucun résultat. " + (detail[-1] if detail else ""))
        brut = json.loads(sortie.read_text(encoding="utf-8"))
        if not brut.get("ok"):
            raise ErreurDOE(message_erreur_r(str(brut.get("erreur", "Erreur de calcul."))))
        if not conserver:
            shutil.rmtree(dossier, ignore_errors=True)
        return brut, dossier
    except Exception:
        shutil.rmtree(dossier, ignore_errors=True)
        raise


def executer_r(plan, commande, params, echelle=1.0, alpha=0.05):
    brut, dossier = appeler_r(commande, {**params, "echelle": echelle, "alpha_test": alpha}, plan)
    return Resultat(brut, dossier)


def generer_plan(famille, commande, params, facteurs):
    """Construit un plan avec R. facteurs : définition envoyée à R (conservée dans le plan)."""
    brut, dossier = appeler_r(commande, params, None, conserver=False)
    cols = {str(k): _liste(v) for k, v in (brut.get("plan") or {}).items()}
    if not cols:
        raise ErreurDOE("R n'a produit aucun plan.")
    n = len(next(iter(cols.values())))
    if n > MAX_ESSAIS:
        raise ErreurDOE(f"Le plan compte {n} essais : le maximum est {MAX_ESSAIS}.")
    tables = {}
    for nom, t in (brut.get("tables") or {}).items():
        if isinstance(t, dict):
            tables[nom] = {c: _cellules(v) for c, v in t.items()}
    meta = brut.get("meta") or {}
    return Plan(famille, facteurs, cols, meta, str(brut.get("titre", "")), [str(x) for x in _liste(brut.get("lignes"))], tables)


# =============================================================================
#  Rapport PDF (reportlab)
# =============================================================================
def verifier_reportlab():
    try:
        import reportlab  # noqa: F401
    except ImportError:
        return False, "Le module reportlab est absent. Installer : sudo apt install -y python3-reportlab"
    return True, ""


def _polices_pdf():
    """Enregistre DejaVu (Linux) ou Arial / Consolas (Windows) si présents (accents, α, −, ²), sinon Helvetica / Courier. Retourne (normale, gras, chasse fixe)."""
    from reportlab.pdfbase import pdfmetrics
    from reportlab.pdfbase.ttfonts import TTFont
    windir = Path(os.environ.get("WINDIR", r"C:\Windows")) / "Fonts"
    jeux = [("/usr/share/fonts/truetype/dejavu", "DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSansMono.ttf"),
            ("/usr/share/fonts/dejavu", "DejaVuSans.ttf", "DejaVuSans-Bold.ttf", "DejaVuSansMono.ttf"),
            (str(windir), "arial.ttf", "arialbd.ttf", "consola.ttf"),
            (str(windir), "segoeui.ttf", "segoeuib.ttf", "consola.ttf"),
            (str(windir), "arial.ttf", "arialbd.ttf", "cour.ttf")]
    for dossier, normal, gras, fixe in jeux:
        d = Path(dossier)
        if (d / normal).is_file() and (d / gras).is_file() and (d / fixe).is_file():
            try:
                pdfmetrics.registerFont(TTFont("DOE-Sans", str(d / normal)))
                pdfmetrics.registerFont(TTFont("DOE-Sans-Bold", str(d / gras)))
                pdfmetrics.registerFont(TTFont("DOE-Mono", str(d / fixe)))
                return "DOE-Sans", "DOE-Sans-Bold", "DOE-Mono"
            except Exception:
                continue
    return "Helvetica", "Helvetica-Bold", "Courier"


def generer_pdf(chemin, titre_famille, plans, entrees, meta=None):
    """Rapport PDF. plans : [(clé de famille, Plan)] ; entrees : [(clé de famille, heure ISO, Resultat)] ; meta : titre, auteur, conclusion."""
    import textwrap
    from reportlab.lib import colors
    from reportlab.lib.pagesizes import A4
    from reportlab.lib.styles import ParagraphStyle
    from reportlab.lib.units import mm
    from reportlab.pdfbase.pdfmetrics import stringWidth
    from reportlab.platypus import Image, PageBreak, Paragraph, Preformatted, SimpleDocTemplate, Spacer, Table, TableStyle
    from xml.sax.saxutils import escape

    normal, gras, fixe = _polices_pdf()
    bleu = colors.HexColor("#1f4e8c")
    st_h1 = ParagraphStyle("h1", fontName=gras, fontSize=18, textColor=bleu, spaceAfter=6, leading=22)
    st_h2 = ParagraphStyle("h2", fontName=gras, fontSize=13, textColor=bleu, spaceBefore=6, spaceAfter=4, leading=16)
    st_h3 = ParagraphStyle("h3", fontName=gras, fontSize=10, textColor=bleu, spaceBefore=6, spaceAfter=3)
    st_p = ParagraphStyle("p", fontName=normal, fontSize=9, leading=12)
    st_pet = ParagraphStyle("pet", fontName=normal, fontSize=8, leading=10, textColor=colors.HexColor("#555555"))
    st_rem = ParagraphStyle("rem", fontName=normal, fontSize=8.5, leading=11, textColor=colors.HexColor("#8a5a00"))
    st_pre = ParagraphStyle("pre", fontName=fixe, fontSize=7.5, leading=9.2)
    marge = 15 * mm
    largeur = A4[0] - 2 * marge

    def pied(canvas, doc):
        canvas.saveState()
        canvas.setFont(normal, 7.5)
        canvas.setFillColor(colors.HexColor("#666666"))
        canvas.drawString(marge, 9 * mm, f"{TITRE} — JFBConseils")
        canvas.drawRightString(A4[0] - marge, 9 * mm, f"Page {doc.page}")
        canvas.restoreState()

    def tableau(cols, rows, entetes, taille=7.5):
        data = [[str(e) for e in entetes]] + [[("" if v is None else str(v)) for v in r] for r in rows]
        larg = [max(stringWidth(l, gras if i == 0 else normal, taille) for i, l in enumerate(col_)) + 8 for col_ in zip(*data)]
        if sum(larg) > largeur:
            larg = [w * largeur / sum(larg) for w in larg]
        t = Table(data, colWidths=larg, repeatRows=1, hAlign="LEFT")
        t.setStyle(TableStyle([("FONTNAME", (0, 0), (-1, 0), gras), ("FONTNAME", (0, 1), (-1, -1), normal), ("FONTSIZE", (0, 0), (-1, -1), taille),
                               ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#eef3fa")), ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#bbbbbb")),
                               ("ALIGN", (1, 1), (-1, -1), "RIGHT"), ("ALIGN", (0, 0), (-1, 0), "CENTER"), ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
                               ("TOPPADDING", (0, 0), (-1, -1), 1.5), ("BOTTOMPADDING", (0, 0), (-1, -1), 1.5)]))
        return t

    def texte_fixe(lignes):
        sortie = []
        for l in lignes:
            sortie += textwrap.wrap(l, 112, subsequent_indent="    ", drop_whitespace=False, replace_whitespace=False) or [""]
        return Preformatted("\n".join(sortie), st_pre)

    meta = meta or {}
    titre_rapport = (meta.get("titre") or "").strip() or "Rapport — plans d'expériences"
    auteur = (meta.get("auteur") or "").strip()
    el = [Paragraph(escape(titre_rapport), st_h1),
          Paragraph(f"Établi le {datetime.datetime.now().strftime('%d/%m/%Y à %H:%M')}" + (f" par {escape(auteur)}" if auteur else "") + ".", st_p), Spacer(1, 6)]
    conclusion = (meta.get("conclusion") or "").strip()
    if conclusion:
        el.append(Paragraph("Conclusions et commentaires", st_h2))
        for par in conclusion.split("\n"):
            el.append(Paragraph(escape(par) if par.strip() else "&nbsp;", st_p))
        el.append(Spacer(1, 8))
    for cle, plan in plans:
        el.append(Paragraph(f"Plan — {escape(titre_famille(cle))}", st_h2))
        el.append(Paragraph(f"{escape(plan.titre)} — {plan.n} essais.", st_p))
        el.append(Spacer(1, 4))
        cols = plan.ordre_colonnes()
        rows = [[fmt_nombre(plan.cols[c][i], 6) if isinstance(plan.cols[c][i], float) else plan.cols[c][i] for c in cols] for i in range(plan.n)]
        el.append(tableau(cols, rows, cols))
        if plan.lignes:
            el += [Spacer(1, 4), texte_fixe(plan.lignes)]
        el.append(Spacer(1, 10))
    for cle, heure, r in entrees:
        el.append(PageBreak() if el and (plans or len(el) > 4) else Spacer(1, 1))
        el.append(Paragraph(escape(r.titre), st_h2))
        el.append(Paragraph(f"{escape(titre_famille(cle))} — {escape(heure.replace('T', ' '))}", st_pet))
        el.append(Spacer(1, 4))
        if r.lignes:
            el.append(texte_fixe(r.lignes))
        for nom, (cols, rows) in r.tables.items():
            lib = nom in r.libres
            el.append(Paragraph(escape(libelle(nom)), st_h3))
            el.append(tableau(cols, [[fmt_cellule(c, v, lib) for c, v in zip(cols, ligne)] for ligne in rows],
                              [str(c) if lib else libelle(c) for c in cols]))
        for a in r.avertissements:
            el.append(Paragraph("Remarque : " + escape(a), st_rem))
        for f in r.figures:
            try:
                im = Image(str(f))
                k = min(1.0, largeur / im.imageWidth, (A4[1] - 2 * marge - 20 * mm) / im.imageHeight)
                im.drawWidth, im.drawHeight = im.imageWidth * k, im.imageHeight * k
                el += [Spacer(1, 6), im]
            except Exception:
                pass
    doc = SimpleDocTemplate(str(chemin), pagesize=A4, leftMargin=marge, rightMargin=marge, topMargin=marge, bottomMargin=16 * mm,
                            title=titre_rapport, author=auteur or "JFBConseils")
    doc.build(el, onFirstPage=pied, onLaterPages=pied)


# =============================================================================
#  Projet : enregistrement et reprise
# =============================================================================
RE_FIGURE_PROJET = re.compile(r"^figures/(\d{1,5})/([A-Za-z0-9_.\-]{1,80}\.png)$")
LIMITE_JSON_PROJET = 200_000_000
LIMITE_PNG_PROJET = 30_000_000


def enregistrer_projet(chemin, plans, entrees, meta=None):
    """plans : {famille: Plan} ; entrees : liste de (famille, heure, Resultat, inclus)."""
    projet = {"format": FORMAT_PROJET, "version": VERSION_PROJET, "enregistre": datetime.datetime.now().isoformat(timespec="seconds"),
              "meta": meta or {}, "plans": {k: p.vers_dict() for k, p in plans.items() if p is not None}, "journal": []}
    fichiers = []
    for i, (fam, heure, res, inclus) in enumerate(entrees):
        for f in res.figures:
            fichiers.append((f"figures/{i}/{f.name}", f))
        projet["journal"].append({"famille": fam, "heure": heure, "inclus": bool(inclus), "zone": getattr(res, "zone_nom", "") or res.commande, "brut": res.brut})
    chemin = Path(chemin)
    tmp = chemin.with_name(chemin.name + ".tmp")
    try:
        with zipfile.ZipFile(tmp, "w", zipfile.ZIP_DEFLATED) as z:
            z.writestr("projet.json", json.dumps(projet, ensure_ascii=False))
            for nom, f in fichiers:
                z.write(f, nom)
        os.replace(tmp, chemin)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def lire_projet(chemin):
    invalide = ErreurDOE("Ce fichier n'est pas un projet valide.")
    try:
        z = zipfile.ZipFile(chemin)
    except (zipfile.BadZipFile, OSError):
        raise invalide
    with z:
        infos = {i.filename: i for i in z.infolist()}
        if "projet.json" not in infos or infos["projet.json"].file_size > LIMITE_JSON_PROJET or len(infos) > 20_000:
            raise invalide
        try:
            projet = json.loads(z.read("projet.json").decode("utf-8"))
        except (ValueError, UnicodeDecodeError):
            raise invalide
        if not isinstance(projet, dict) or projet.get("format") != FORMAT_PROJET:
            raise invalide
        version = projet.get("version")
        if not isinstance(version, int) or version > VERSION_PROJET:
            raise ErreurDOE("Ce projet a été créé par une version plus récente du programme.")
        plans = {}
        for fam, d in (projet.get("plans") or {}).items():
            plans[fam] = Plan.depuis_dict(d)
        entrees = []
        journal = projet.get("journal")
        for i, e in enumerate(journal if isinstance(journal, list) else []):
            if not isinstance(e, dict) or not isinstance(e.get("brut"), dict):
                raise invalide
            dossier = Path(tempfile.mkdtemp(prefix="doe_"))
            _dossiers_temp.append(dossier)
            for nom, info in infos.items():
                m = RE_FIGURE_PROJET.match(nom)
                if m and int(m.group(1)) == i and info.file_size <= LIMITE_PNG_PROJET:
                    (dossier / m.group(2)).write_bytes(z.read(nom))
            res = Resultat(e["brut"], dossier)
            res.zone_nom = str(e.get("zone") or res.commande or "")
            entrees.append((str(e.get("famille", "")), str(e.get("heure", "")), res, bool(e.get("inclus", True))))
    meta = projet.get("meta") if isinstance(projet.get("meta"), dict) else {}
    return meta, plans, entrees


# =============================================================================
#  Interface — éléments communs
# =============================================================================
def charger_image(chemin, largeur_max, hauteur_max=None, agrandir=False):
    """PhotoImage ajustée à largeur_max × hauteur_max (proportions conservées)."""
    import tkinter as tk
    try:
        from PIL import Image, ImageTk
        im = Image.open(chemin)
        ratio = largeur_max / im.width
        if hauteur_max:
            ratio = min(ratio, hauteur_max / im.height)
        if not agrandir:
            ratio = min(ratio, 1.0)
        if abs(ratio - 1.0) > 0.01:
            im = im.resize((max(1, int(im.width * ratio)), max(1, int(im.height * ratio))), Image.LANCZOS)
        return ImageTk.PhotoImage(im)
    except Exception:
        pass
    photo = tk.PhotoImage(file=str(chemin))
    ratio = largeur_max / photo.width()
    if hauteur_max:
        ratio = min(ratio, hauteur_max / photo.height())
    if ratio < 0.99:
        photo = photo.subsample(math.ceil(1 / ratio))
    return photo


def echelle_ecran(root):
    return max(1.0, min(2.0, root.winfo_screenwidth() * 0.96 / 900, root.winfo_screenheight() * 0.88 / 600))


def _placer_fenetre(win, parent, largeur_min=460):
    win.update_idletasks()
    w, h = max(win.winfo_reqwidth(), largeur_min), win.winfo_reqheight() + 8
    win.minsize(w, h)
    try:
        x = parent.winfo_rootx() + (parent.winfo_width() - w) // 2
        y = parent.winfo_rooty() + (parent.winfo_height() - h) // 3
    except Exception:
        x = y = 100
    win.geometry(f"{w}x{h}+{max(x, 0)}+{max(y, 0)}")


def decoder_texte(brut):
    """Décode un fichier texte : UTF-8 (avec ou sans BOM), à défaut Windows (cp1252), à défaut latin-1."""
    for enc in ("utf-8-sig", "cp1252", "latin-1"):
        try:
            return brut.decode(enc)
        except UnicodeDecodeError:
            continue
    return brut.decode("latin-1", "replace")


def choisir_feuille(parent, noms):
    """Fenêtre de choix d'une feuille d'un classeur ; retourne son nom, ou None si l'utilisateur annule."""
    import tkinter as tk
    from tkinter import ttk
    win = tk.Toplevel(parent)
    win.title(TITRE)
    win.transient(parent)
    res = {"nom": None}
    ttk.Label(win, text="Ce classeur contient plusieurs feuilles. Choisir celle à lire :").pack(padx=14, pady=(12, 6), anchor="w")
    lb = tk.Listbox(win, exportselection=False, height=min(12, len(noms)), width=44)
    for n in noms:
        lb.insert("end", n)
    lb.selection_set(0)
    lb.pack(padx=14, pady=4, fill="both", expand=True)

    def ok(_e=None):
        s = lb.curselection()
        res["nom"] = noms[s[0]] if s else None
        win.destroy()
    barre = ttk.Frame(win)
    barre.pack(pady=10)
    ttk.Button(barre, text="OK", command=ok).pack(side="left", padx=4)
    ttk.Button(barre, text="Annuler", command=win.destroy).pack(side="left", padx=4)
    lb.bind("<Double-Button-1>", ok)
    win.bind("<Return>", ok)
    win.bind("<KP_Enter>", ok)
    win.bind("<Escape>", lambda e: win.destroy())
    _placer_fenetre(win, parent, 380)
    win.grab_set()
    win.wait_window()
    return res["nom"]


def lire_fichier_texte(chemin, parent=None):
    """Contenu d'un fichier de données sous forme de texte (csv, txt, tsv, dat, ou classeur .xlsx). Un classeur de plusieurs feuilles
    demande laquelle lire ; None si l'utilisateur annule. Lève ErreurDOE si le fichier est illisible."""
    p = Path(chemin)
    ext = p.suffix.lower()
    if ext in (".xls", ".ods", ".xlsm"):
        raise ErreurDOE("Format non pris en charge : enregistrer le classeur en .xlsx ou en .csv.")
    if ext != ".xlsx":
        try:
            return decoder_texte(p.read_bytes())
        except OSError as e:
            raise ErreurDOE(str(e))
    try:
        import openpyxl
    except ImportError:
        raise ErreurDOE("Lecture .xlsx indisponible : installer openpyxl (Linux : sudo apt install -y python3-openpyxl ; Windows : pip install openpyxl) ou enregistrer le classeur en .csv.")
    try:
        wb = openpyxl.load_workbook(p, read_only=True, data_only=True)
    except Exception as e:
        raise ErreurDOE(f"Classeur illisible : {e}")
    try:
        noms = list(wb.sheetnames)
        nom = noms[0]
        if len(noms) > 1:
            nom = choisir_feuille(parent, noms) if parent is not None else noms[0]
            if nom is None:
                return None
        lignes = []
        for row in wb[nom].iter_rows(values_only=True):
            if row is None or all(c is None or str(c).strip() == "" for c in row):
                continue
            lignes.append("\t".join("" if c is None else (repr(c) if isinstance(c, float) else str(c)).replace("\t", " ").replace("\n", " ")
                                    for c in row))
    finally:
        wb.close()
    if not lignes:
        raise ErreurDOE("La feuille choisie est vide.")
    return "\n".join(lignes)


def boite_dialogue(parent, titre, message, boutons=("OK",), defaut=0, details=None):
    """Boîte de dialogue à boutons personnalisés ; retourne l'indice du bouton choisi (le dernier si fermée)."""
    import tkinter as tk
    from tkinter import ttk
    win = tk.Toplevel(parent)
    win.title(titre)
    win.transient(parent)
    choix = {"i": len(boutons) - 1}

    def fin(i):
        choix["i"] = i
        win.destroy()
    cadre = ttk.Frame(win, padding=(16, 14, 16, 12))
    cadre.pack(fill="both", expand=True)
    barre = ttk.Frame(cadre)
    barre.pack(side="bottom", anchor="e", pady=(14, 0))
    boutons_tk = []
    for i, texte in enumerate(boutons):
        b = tk.Button(barre, text=texte, command=lambda i=i: fin(i), padx=14, pady=3, default="active" if i == defaut else "normal")
        b.pack(side="left", padx=4)
        boutons_tk.append(b)
    if message:
        ttk.Label(cadre, text=message, wraplength=520, justify="left", font=("TkDefaultFont", 10, "bold")).pack(anchor="w", fill="x", pady=(0, 6))
    if details:
        grille = ttk.Frame(cadre)
        grille.pack(anchor="w", fill="x")
        for r, (lib, val) in enumerate(details):
            ttk.Label(grille, text=f"{lib} :").grid(row=r, column=0, sticky="nw", padx=(0, 6), pady=2)
            ttk.Label(grille, text=val, wraplength=440, justify="left").grid(row=r, column=1, sticky="nw", pady=2)
    win.bind("<Escape>", lambda e: fin(len(boutons) - 1))
    win.bind("<Return>", lambda e: fin(defaut))
    win.bind("<KP_Enter>", lambda e: fin(defaut))
    win.protocol("WM_DELETE_WINDOW", lambda: fin(len(boutons) - 1))
    _placer_fenetre(win, parent)
    win.update()
    try:
        win.grab_set()
        boutons_tk[defaut].focus_set()
    except Exception:
        pass
    parent.wait_window(win)
    return choix["i"]


def choisir_fichier_ecriture(parent, **options):
    from tkinter import filedialog
    while True:
        try:
            chemin = filedialog.asksaveasfilename(parent=parent, confirmoverwrite=False, **options)
        except Exception:
            chemin = filedialog.asksaveasfilename(parent=parent, **options)
        if not chemin:
            return ""
        p = Path(chemin)
        if not p.exists():
            return chemin
        rep = boite_dialogue(parent, TITRE, "Ce fichier existe déjà. Voulez-vous le remplacer ?", ("Remplacer", "Choisir un autre nom", "Annuler"),
                             defaut=1, details=[("Dossier", str(p.parent)), ("Fichier", p.name)])
        if rep == 0:
            return chemin
        if rep == 2:
            return ""
        options["initialdir"], options["initialfile"] = str(p.parent), p.name


def suivre_largeur(etiquette, conteneur, marge=24):
    """Le texte d'une étiquette passe à la ligne à la largeur disponible de son conteneur (suit l'élargissement de la fenêtre)."""
    def maj(e=None):
        try:
            larg = conteneur.winfo_width() - marge
            if larg > 200:
                etiquette.configure(wraplength=larg)
        except Exception:
            pass
    conteneur.bind("<Configure>", maj, add="+")


def placer_volet(pan, fraction, minimum=0, essai=0):
    """Place le séparateur d'un PanedWindow à une fraction de sa taille ; réessaie tant que la zone n'est pas affichée."""
    try:
        horiz = str(pan.cget("orient")) == "horizontal"
        taille = pan.winfo_width() if horiz else pan.winfo_height()
        if taille < 200:
            raise ValueError("zone non affichée")
        pan.sashpos(0, max(int(taille * fraction), minimum))
    except Exception:
        if essai < 10:
            pan.after(150, lambda: placer_volet(pan, fraction, minimum, essai + 1))


class CadreDefilant:
    """Zone à défilement vertical ; les widgets se placent dans .interieur."""

    def __init__(self, parent):
        import tkinter as tk
        from tkinter import ttk
        self.frame = ttk.Frame(parent)
        self.canvas = tk.Canvas(self.frame, highlightthickness=0, borderwidth=0)
        sb = ttk.Scrollbar(self.frame, orient="vertical", command=self.canvas.yview)
        self.interieur = ttk.Frame(self.canvas)
        self.interieur.bind("<Configure>", lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all")))
        self._fen = self.canvas.create_window((0, 0), window=self.interieur, anchor="nw")
        self.canvas.bind("<Configure>", lambda e: self.canvas.itemconfigure(self._fen, width=e.width))
        self.canvas.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        self.canvas.pack(side="left", fill="both", expand=True)
        self.canvas.bind("<Enter>", self._lier)
        self.canvas.bind("<Leave>", self._delier)
        self.interieur.bind("<Enter>", self._lier)

    def _lier(self, _e=None):
        self.canvas.bind_all("<MouseWheel>", self._roulette)
        self.canvas.bind_all("<Button-4>", lambda e: self.canvas.yview_scroll(-2, "units"))
        self.canvas.bind_all("<Button-5>", lambda e: self.canvas.yview_scroll(2, "units"))

    def _delier(self, _e=None):
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            self.canvas.unbind_all(seq)

    def _roulette(self, e):
        self.canvas.yview_scroll(-1 if e.delta > 0 else 1, "units")


class PanneauGraphiques:
    """Affiche des graphiques PNG ajustés à la place disponible ; ◀ ▶ pour passer de l'un à l'autre."""

    def __init__(self, parent, plein_ecran=None, fermer=None):
        import tkinter as tk
        from tkinter import ttk
        self.frame = ttk.Frame(parent)
        self.figures, self.i, self.photo, self._job, self._taille = [], 0, None, None, (0, 0)
        barre = ttk.Frame(self.frame)
        barre.pack(fill="x", pady=(0, 4))
        ttk.Button(barre, text="◀", width=3, command=lambda: self.aller(-1)).pack(side="left")
        self.lbl = ttk.Label(barre, text="", width=16, anchor="center")
        self.lbl.pack(side="left")
        ttk.Button(barre, text="▶", width=3, command=lambda: self.aller(1)).pack(side="left")
        ttk.Button(barre, text="Copier le graphique", command=self.copier).pack(side="left", padx=(10, 0))
        ttk.Button(barre, text="Enregistrer le graphique…", command=self.enregistrer).pack(side="left", padx=10)
        if plein_ecran:
            ttk.Button(barre, text="Plein écran", command=plein_ecran).pack(side="left")
        if fermer:
            ttk.Button(barre, text="Fermer", command=fermer).pack(side="right")
        self.zone = tk.Canvas(self.frame, background="white", highlightthickness=1, highlightbackground="#999999")
        self.zone.pack(fill="both", expand=True)
        self.zone.bind("<Configure>", self._reajuster)

    def definir(self, figures):
        self.figures = list(figures)
        self.i = 0
        self.afficher()

    def aller(self, pas):
        if len(self.figures) > 1:
            self.i = (self.i + pas) % len(self.figures)
            self.afficher()

    def afficher(self):
        self.zone.delete("all")
        self.photo = None
        w, h = self.zone.winfo_width(), self.zone.winfo_height()
        self._taille = (w, h)
        if not self.figures:
            self.lbl.configure(text="")
            return
        self.lbl.configure(text=f"Graphique {self.i + 1} / {len(self.figures)}")
        try:
            self.photo = charger_image(self.figures[self.i], max(200, w - 8), max(150, h - 8), agrandir=True)
            self.zone.create_image(w // 2, h // 2, image=self.photo)
        except Exception as e:
            self.zone.create_text(10, 10, anchor="nw", text=f"Affichage impossible : {e}")

    def _reajuster(self, _e=None):
        if self._job:
            self.frame.after_cancel(self._job)
        self._job = self.frame.after(200, self._maj)

    def _maj(self):
        self._job = None
        w, h = self.zone.winfo_width(), self.zone.winfo_height()
        if self.figures and (abs(w - self._taille[0]) > 20 or abs(h - self._taille[1]) > 20):
            self.afficher()

    def enregistrer(self):
        if not self.figures:
            return
        src = self.figures[self.i]
        chemin = choisir_fichier_ecriture(self.frame.winfo_toplevel(), title="Enregistrer le graphique", defaultextension=".png", initialfile=src.name,
                                          filetypes=[("Image PNG", "*.png")], initialdir=str(Path.home()))
        if chemin:
            shutil.copy(src, chemin)

    def copier(self):
        """Place le graphique affiché dans le presse-papiers (collage dans Writer, Word, etc.)."""
        from tkinter import messagebox
        parent = self.frame.winfo_toplevel()
        if not self.figures:
            messagebox.showinfo(TITRE, "Rien à copier : aucun graphique n'est affiché.", parent=parent)
            return
        src = str(self.figures[self.i])
        if EST_WINDOWS:
            try:
                ps = ("Add-Type -AssemblyName System.Windows.Forms; Add-Type -AssemblyName System.Drawing; "
                      "$i=[System.Drawing.Image]::FromFile($env:DOE_IMAGE); [System.Windows.Forms.Clipboard]::SetImage($i); $i.Dispose()")
                r = subprocess.run(["powershell", "-NoProfile", "-STA", "-Command", ps], timeout=30, env=dict(os.environ, DOE_IMAGE=src),
                                   capture_output=True, text=True, **options_processus())
                if r.returncode != 0:
                    raise RuntimeError((r.stderr or "échec PowerShell").strip().splitlines()[0])
                return
            except Exception as e:
                messagebox.showerror(TITRE, f"Copie impossible : {e}\n\n« Enregistrer le graphique… » crée un fichier PNG à insérer.", parent=parent)
            return
        # Outil selon la session : wl-copy sous Wayland, xclip sous X11 ; en cas d'échec, l'autre outil est essayé
        wl, xc = ["wl-copy", "--type", "image/png"], ["xclip", "-selection", "clipboard", "-t", "image/png"]
        ordre = [wl, xc] if os.environ.get("WAYLAND_DISPLAY") else [xc, wl]
        erreurs = []
        for cmd in ordre:
            if not shutil.which(cmd[0]):
                continue
            try:
                if cmd[0] == "wl-copy":
                    import tempfile
                    with open(src, "rb") as f, tempfile.TemporaryFile() as err:
                        r = subprocess.run(cmd, stdin=f, stdout=subprocess.DEVNULL, stderr=err, timeout=10)
                        err.seek(0)
                        msg = err.read().decode("utf-8", "replace").strip()
                    if r.returncode != 0:
                        raise RuntimeError(msg or f"code {r.returncode}")
                else:
                    pr = subprocess.Popen(cmd + ["-i", src], stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)   # xclip reste actif pour servir le presse-papiers
                    try:
                        if pr.wait(timeout=1.5) != 0:     # xclip passe en arrière-plan (code 0) pour servir le presse-papiers
                            raise RuntimeError(pr.stderr.read().decode("utf-8", "replace").strip() or f"code {pr.returncode}")
                    except subprocess.TimeoutExpired:
                        pass                             # encore actif au premier plan : il sert le presse-papiers
                return
            except Exception as e:
                erreurs.append(f"{cmd[0]} : {e}")
        if erreurs:
            if not shutil.which("xclip") and not os.environ.get("WAYLAND_DISPLAY"):
                erreurs.append("xclip n'est pas installé : sudo apt install -y xclip")
            messagebox.showerror(TITRE, "Copie impossible :\n" + "\n".join(erreurs)
                                 + "\n\n« Enregistrer le graphique… » crée un fichier PNG à insérer.", parent=parent)
            return
        messagebox.showinfo(TITRE, "La copie dans le presse-papiers demande l'outil « xclip » (ou « wl-clipboard » sous Wayland) :\n"
                                   "sudo apt install -y xclip\n\nEn attendant, « Enregistrer le graphique… » crée un fichier PNG à insérer.", parent=parent)


class Visionneuse:
    def __init__(self, parent, figures):
        import tkinter as tk
        self.win = tk.Toplevel(parent)
        self.win.title(f"{TITRE} — graphiques")
        sw, sh = self.win.winfo_screenwidth(), self.win.winfo_screenheight()
        self.win.geometry(f"{int(sw * 0.96)}x{int(sh * 0.90)}+{int(sw * 0.02)}+0")
        self.panneau = PanneauGraphiques(self.win, fermer=self.win.destroy)
        self.panneau.frame.pack(fill="both", expand=True, padx=8, pady=8)
        self.win.bind("<Left>", lambda e: self.panneau.aller(-1))
        self.win.bind("<Right>", lambda e: self.panneau.aller(1))
        self.win.bind("<Escape>", lambda e: self.win.destroy())
        self.win.update_idletasks()
        self.panneau.definir(figures)


class EntreeJournal:
    def __init__(self, famille, zone, res, heure=None, inclus=True):
        self.famille, self.zone, self.res, self.inclus = famille, zone, res, inclus
        self.heure = heure or datetime.datetime.now().isoformat(timespec="seconds")


class ZoneResultat:
    """Texte à chasse fixe à gauche, graphiques à droite (séparateur déplaçable)."""

    def __init__(self, parent, app, famille, nom):
        import tkinter as tk
        from tkinter import ttk, font as tkfont
        self.app, self.famille, self.nom = app, famille, nom
        self.resultat = None
        self.frame = ttk.Frame(parent)
        barre = ttk.Frame(self.frame)
        barre.pack(fill="x", pady=(6, 2))
        ttk.Button(barre, text="Enregistrer le résultat…", command=self.enregistrer).pack(side="left")
        ttk.Button(barre, text="Copier le texte", command=lambda: self.copier("texte")).pack(side="left", padx=(8, 0))
        ttk.Button(barre, text="Copier pour Writer (tableaux)", command=lambda: self.copier("writer")).pack(side="left", padx=(8, 0))
        ttk.Button(barre, text="Copier pour Calc (tableaux)", command=lambda: self.copier("calc")).pack(side="left", padx=(8, 0))
        ttk.Button(barre, text="Graphiques en plein écran…", command=self.agrandir).pack(side="left", padx=8)
        self.pan = ttk.PanedWindow(self.frame, orient="horizontal")
        self.pan.pack(fill="both", expand=True)
        gauche = ttk.Frame(self.pan)
        self.texte = tk.Text(gauche, wrap="none", height=10, width=40, state="disabled", padx=8, pady=6,
                             font=tkfont.nametofont("TkFixedFont"), background="white", relief="solid", borderwidth=1)
        sy = ttk.Scrollbar(gauche, orient="vertical", command=self.texte.yview)
        sx = ttk.Scrollbar(gauche, orient="horizontal", command=self.texte.xview)
        self.texte.configure(yscrollcommand=sy.set, xscrollcommand=sx.set)
        sx.pack(side="bottom", fill="x")
        sy.pack(side="right", fill="y")
        self.texte.pack(side="left", fill="both", expand=True)
        self.pan.add(gauche, weight=2)
        self.graphes = PanneauGraphiques(self.pan, plein_ecran=self.agrandir)
        self._graphes_visibles = False
        gras = tkfont.nametofont("TkFixedFont").copy()
        gras.configure(weight="bold")
        self.texte.tag_configure("titre", font=gras, foreground="#1f4e8c")
        self.texte.tag_configure("remarque", foreground="#8a5a00")
        self.texte.tag_configure("erreur", foreground="#b00020")
        self.texte.tag_configure("section", font=gras)

    def _montrer_graphes(self, oui):
        if oui and not self._graphes_visibles:
            self.pan.add(self.graphes.frame, weight=3)
            self._graphes_visibles = True
            self.frame.after(80, self._placer_separateur)
            self.frame.after(500, lambda: self._placer_separateur(1))
        elif not oui and self._graphes_visibles:
            self.pan.forget(self.graphes.frame)
            self._graphes_visibles = False

    def _placer_separateur(self, essai=0):
        try:
            larg = self.pan.winfo_width()
            if larg < 200:
                raise ValueError("zone non affichée")
            pos = self.pan.sashpos(0)
            if essai == 0 or pos < 0.15 * larg or pos > 0.85 * larg:
                self.pan.sashpos(0, int(larg * 0.42))
        except Exception:
            if essai < 8:
                self.frame.after(150, lambda: self._placer_separateur(essai + 1))

    def agrandir(self):
        from tkinter import messagebox
        if self.resultat is None or not self.resultat.figures:
            messagebox.showinfo(TITRE, "Aucun graphique à agrandir.")
            return
        Visionneuse(self.app.root, self.resultat.figures)

    def _ecrire(self, contenu, tag=None):
        self.texte.insert("end", contenu, tag or ())

    def vider(self):
        self.texte.configure(state="normal")
        self.texte.delete("1.0", "end")
        self.texte.configure(state="disabled")

    def reinitialiser(self):
        self.resultat = None
        self._montrer_graphes(False)
        self.graphes.definir([])
        self.vider()

    def afficher_erreur(self, message):
        self.reinitialiser()
        self.texte.configure(state="normal")
        self._ecrire("Erreur : " + message + "\n", "erreur")
        self.texte.configure(state="disabled")

    def afficher(self, res):
        self.resultat = res
        self.vider()
        t = self.texte
        t.configure(state="normal")
        self._ecrire(res.titre + "\n", "titre")
        self._ecrire("=" * len(res.titre) + "\n\n")
        if res.lignes:
            self._ecrire("\n".join(res.lignes) + "\n\n")
        for nom, (cols, rows) in res.tables.items():
            self._ecrire(libelle(nom) + "\n", "section")
            self._ecrire(table_texte(cols, rows, libre=nom in res.libres) + "\n\n")
        for a in res.avertissements:
            self._ecrire("Remarque : " + a + "\n", "remarque")
        t.configure(state="disabled")
        t.yview_moveto(0)
        self._montrer_graphes(bool(res.figures))
        self.graphes.definir(res.figures)

    def copier(self, mode):
        """texte : texte à chasse fixe ; writer : titre, lignes et tableaux (HTML) ; calc : tableaux séparés par des tabulations."""
        from tkinter import messagebox
        res = self.resultat
        if res is None:
            messagebox.showinfo(TITRE, "Aucun résultat à copier.")
            return
        racine = self.app.root
        if mode == "calc":
            contenu = res.tableaux_tableur()
            if not contenu.strip():
                messagebox.showinfo(TITRE, "Ce résultat ne contient aucun tableau.")
                return
            racine.clipboard_clear()
            racine.clipboard_append(contenu + "\n")
            racine.update()
            self.app.statut("Tableaux copiés : Ctrl+V dans une feuille Calc.")
        elif mode == "writer":
            forme = copier_presse_papiers(racine, res.texte(), res.html())
            self.app.statut("Résultat copié avec des tableaux : Ctrl+V dans Writer." if forme == "html" else
                            "Résultat copié en texte (pour des tableaux dans Writer : sudo apt install xclip).")
        else:
            racine.clipboard_clear()
            racine.clipboard_append(res.texte() + "\n")
            racine.update()
            self.app.statut("Résultat copié en texte : Ctrl+V pour le coller.")

    def enregistrer(self):
        from tkinter import messagebox
        if self.resultat is None:
            messagebox.showinfo(TITRE, "Aucun résultat à enregistrer.")
            return
        chemin = choisir_fichier_ecriture(self.app.root, title="Enregistrer le résultat", defaultextension=".txt",
                                          filetypes=[("Texte", "*.txt")], initialdir=str(Path.home()))
        if not chemin:
            return
        p = Path(chemin)
        p.write_text(self.resultat.texte() + "\n", encoding="utf-8")
        for f in self.resultat.figures:
            shutil.copy(f, p.with_name(f"{p.stem}_{f.name}"))
        self.app.statut(f"Résultat enregistré : {p.name}" + (" (figures PNG à côté)" if self.resultat.figures else ""))


class DialogueTablePlans:
    """Table de choix des plans à 2 niveaux : facteurs × essais, colorée selon la résolution (rouge III, orange IV, vert V et plus)."""

    ESSAIS = (4, 8, 16, 32, 64, 128)

    def __init__(self, famille):
        import tkinter as tk
        from tkinter import ttk, font as tkfont
        self.fam = famille
        self.criblage = famille.cle == "criblage"
        self.cel = dict(cellules_table(complets=True))
        self.choix = None
        self.win = tk.Toplevel(famille.app.root)
        self.win.title(f"{TITRE} — choix d'un plan")
        self.win.transient(famille.app.root)
        cadre = ttk.Frame(self.win, padding=12)
        cadre.pack(fill="both", expand=True)
        ttk.Label(cadre, justify="left", wraplength=640,
                  text="Cliquer sur une case (nombre de facteurs × nombre d'essais) pour voir ce que le plan confond ; double-clic ou « Utiliser ce plan » pour le choisir."
                  ).pack(anchor="w")
        grille = ttk.Frame(cadre)
        grille.pack(anchor="w", pady=8)
        police = tkfont.nametofont("TkDefaultFont")
        tk.Label(grille, text="Facteurs ↓  /  Essais →", font=(police.actual("family"), 9, "bold")).grid(row=0, column=0, padx=2, pady=2, sticky="w")
        for j, n in enumerate(self.ESSAIS):
            tk.Label(grille, text=str(n), font=(police.actual("family"), 9, "bold"), width=9).grid(row=0, column=j + 1, padx=1, pady=1)
        self.boites = {}
        kmax = 11
        for i, k in enumerate(range(2, kmax + 1)):
            tk.Label(grille, text=str(k), font=(police.actual("family"), 9, "bold")).grid(row=i + 1, column=0, sticky="e", padx=4)
            for j, n in enumerate(self.ESSAIS):
                v = self.cel.get((k, n))
                if v is None:
                    texte, fond = "", COULEURS_RESOLUTION["vide"]
                else:
                    texte = "Complet" if v[0] is None else ROMAIN.get(v[0], str(v[0]))
                    fond = COULEURS_RESOLUTION[couleur_resolution(v[0])]
                b = tk.Label(grille, text=texte, bg=fond, width=9, height=1, relief="raised" if v else "flat", bd=2, font=(police.actual("family"), 9))
                b.grid(row=i + 1, column=j + 1, padx=1, pady=1)
                if v:
                    b.bind("<Button-1>", lambda e, c=(k, n): self.selectionner(c))
                    b.bind("<Double-Button-1>", lambda e, c=(k, n): (self.selectionner(c), self.utiliser()))
                    b.configure(cursor="hand2")
                self.boites[(k, n)] = b
        leg = ttk.Frame(cadre)
        leg.pack(anchor="w")
        for cle, t in (("rouge", "Résolution III : effets principaux confondus avec des interactions"), ("orange", "Résolution IV : interactions confondues entre elles"),
                       ("vert", "Résolution V et plus (ou plan complet) : pas de confusion")):
            tk.Label(leg, text="   ", bg=COULEURS_RESOLUTION[cle], relief="raised", bd=1).pack(side="left", padx=(0, 3))
            ttk.Label(leg, text=t).pack(side="left", padx=(0, 12))
        self.v_info = tk.StringVar(value="Aucun plan sélectionné.")
        ttk.Label(cadre, textvariable=self.v_info, wraplength=640, justify="left", font=(police.actual("family"), 10, "bold")).pack(anchor="w", pady=(8, 2))
        self.texte = tk.Text(cadre, width=80, height=14, font=tkfont.nametofont("TkFixedFont"), wrap="word")
        self.texte.pack(fill="both", expand=True)
        self.texte.configure(state="disabled")
        barre = ttk.Frame(cadre)
        barre.pack(fill="x", pady=(8, 0))
        self.bt = ttk.Button(barre, text="Utiliser ce plan", command=self.utiliser, state="disabled")
        self.bt.pack(side="right")
        ttk.Button(barre, text="Fermer", command=self.win.destroy).pack(side="right", padx=6)
        self.win.bind("<Escape>", lambda e: self.win.destroy())
        _placer_fenetre(self.win, famille.app.root, 700)

    def selectionner(self, c):
        for cc, b in self.boites.items():
            b.configure(relief="sunken" if cc == c else ("raised" if cc in self.cel else "flat"))
        self.choix = c
        k, n = c
        r, gens = self.cel[c]
        self.bt.configure(state="normal")
        if gens is None:
            self.v_info.set(f"Plan complet 2^{k} — {n} essais")
            texte = phrase_resolution(None)
        else:
            self.v_info.set(f"Plan 2^({k}−{len(gens)}) — {n} essais — résolution {ROMAIN.get(r, r)} — générateurs : {' ; '.join(gens)}")
            texte = phrase_resolution(r) + "\n\n" + table_alias(k, gens)
        self.texte.configure(state="normal")
        self.texte.delete("1.0", "end")
        self.texte.insert("1.0", texte)
        self.texte.configure(state="disabled")

    def utiliser(self):
        if self.choix is None:
            return
        k, n = self.choix
        r, gens = self.cel[self.choix]
        self.fam.appliquer_choix_table(k, gens)
        self.win.destroy()


def ajouter_menu_edition(widget, avant=None, apres=None):
    """Menu contextuel (clic droit) Couper / Copier / Coller / Tout sélectionner pour un champ de saisie ou une zone de texte.
    avant() / apres() sont appelés à l'ouverture et à la fermeture du menu (utile si la perte du focus a un effet)."""
    import tkinter as tk
    if isinstance(widget, tk.Text):
        # Entrée du pavé numérique : sous Linux, Tk ne l'associe pas à un saut de ligne dans une zone de texte
        def retour(_e):
            if str(widget.cget("state")) == "normal":
                widget.insert("insert", "\n")
                widget.see("insert")
            return "break"
        widget.bind("<KP_Enter>", retour)
    menu = tk.Menu(widget, tearoff=0)

    def agir(evenement):
        def f():
            try:
                widget.event_generate(evenement)
            except tk.TclError:
                pass
            widget.focus_set()
        return f

    def tout():
        try:
            if isinstance(widget, tk.Text):
                widget.tag_add("sel", "1.0", "end-1c")
            else:
                widget.select_range(0, "end")
        except tk.TclError:
            pass
        widget.focus_set()
    menu.add_command(label="Couper", command=agir("<<Cut>>"))
    menu.add_command(label="Copier", command=agir("<<Copy>>"))
    menu.add_command(label="Coller", command=agir("<<Paste>>"))
    menu.add_separator()
    menu.add_command(label="Tout sélectionner", command=tout)

    def ouvrir(ev):
        widget.focus_set()
        if avant:
            avant()
        try:
            menu.tk_popup(ev.x_root, ev.y_root)
        finally:
            menu.grab_release()
        if apres:
            widget.after(150, apres)
        return "break"
    widget.bind("<Button-3>", ouvrir)
    if sys.platform == "darwin":
        widget.bind("<Button-2>", ouvrir)
    return menu


class DialogueCentres:
    """Calcul du nombre de points centraux nécessaire pour détecter une courbure avec une puissance donnée."""

    def __init__(self, famille, essais_cube, parametres):
        import tkinter as tk
        from tkinter import ttk, font as tkfont
        self.fam = famille
        self.essais, self.params = essais_cube, parametres
        self.reco = None
        self.win = tk.Toplevel(famille.app.root)
        self.win.title(f"{TITRE} — nombre de points centraux")
        self.win.transient(famille.app.root)
        cadre = ttk.Frame(self.win, padding=12)
        cadre.pack(fill="both", expand=True)
        ttk.Label(cadre, wraplength=520, justify="left",
                  text="Les points centraux (tous les facteurs au milieu de leur domaine) fournissent une estimation de l'erreur (erreur pure) quand le plan "
                       "n'a pas assez d'essais pour la calculer. Indiquer l'effet minimal d'un facteur que l'on veut pouvoir détecter (différence de réponse entre le "
                       "niveau haut et le niveau bas), l'écart-type attendu de la mesure (σ) et la puissance visée : le programme cherche le plus petit nombre de "
                       "points centraux suffisant.").pack(anchor="w")
        g = ttk.Frame(cadre)
        g.pack(anchor="w", pady=8)
        self.v_ecart, self.v_sigma, self.v_puiss = tk.StringVar(), tk.StringVar(), tk.StringVar(value="0,80")
        self.v_alpha = tk.StringVar(value=famille.app.v_alpha.get())
        for i, (t, v) in enumerate((("Effet à détecter (unité de la réponse)", self.v_ecart), ("Écart-type σ de la mesure", self.v_sigma),
                                    ("Puissance visée", self.v_puiss), ("Risque α", self.v_alpha))):
            ttk.Label(g, text=t).grid(row=i, column=0, sticky="e", padx=(0, 6), pady=2)
            ttk.Entry(g, textvariable=v, width=10).grid(row=i, column=1, sticky="w", pady=2)
        ttk.Label(cadre, foreground="#555555", wraplength=520, justify="left",
                  text=f"Plan actuel : {essais_cube} essais aux sommets (répétitions comprises), {parametres} paramètres estimés par le modèle.").pack(anchor="w")
        self.texte = tk.Text(cadre, width=70, height=14, font=tkfont.nametofont("TkFixedFont"), state="disabled")
        self.texte.pack(fill="both", expand=True, pady=(8, 0))
        barre = ttk.Frame(cadre)
        barre.pack(fill="x", pady=(8, 0))
        ttk.Button(barre, text="Calculer", command=self.calculer).pack(side="left")
        self.bt_util = ttk.Button(barre, text="Utiliser ce nombre", command=self.utiliser, state="disabled")
        self.bt_util.pack(side="left", padx=6)
        ttk.Button(barre, text="Fermer", command=self.win.destroy).pack(side="right")
        self.win.bind("<Escape>", lambda e: self.win.destroy())
        _placer_fenetre(self.win, famille.app.root, 600)

    def calculer(self):
        from tkinter import messagebox
        try:
            ecart = lire_nombre(self.v_ecart.get(), "l'effet à détecter")
            sigma = lire_nombre(self.v_sigma.get(), "l'écart-type")
            pw = lire_nombre(self.v_puiss.get(), "la puissance")
            al = lire_alpha(self.v_alpha.get())
            if ecart is None or sigma is None or pw is None:
                raise ErreurDOE("Renseigner l'effet à détecter, l'écart-type et la puissance visée.")
            brut, _ = appeler_r("puissance_centres", {"essais_cube": self.essais, "parametres": self.params, "ecart": ecart, "sigma": sigma,
                                                      "puissance": pw, "alpha": al}, None, conserver=False)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e), parent=self.win)
            return
        lignes = [str(x) for x in _liste(brut.get("lignes"))]
        t = brut.get("tables", {}).get("Puissance", {})
        nc, dd, pu = _liste(t.get("Points_centraux")), _liste(t.get("ddl_erreur")), _liste(t.get("Puissance"))
        lignes += ["", "Points centraux   ddl erreur   Puissance"]
        for a, b, c in list(zip(nc, dd, pu))[:12]:
            lignes.append(f"{int(a):>9}   {int(b):>9}   " + ("—" if c is None else f"{float(c):.3f}".replace(".", ",")))
        self.texte.configure(state="normal")
        self.texte.delete("1.0", "end")
        self.texte.insert("1.0", "\n".join(lignes))
        self.texte.configure(state="disabled")
        r = brut.get("recommande")
        self.reco = int(r) if isinstance(r, (int, float)) else None
        self.bt_util.configure(state="normal" if self.reco else "disabled")

    def utiliser(self):
        if self.reco:
            self.fam.opt["centres"].set(str(self.reco))
            self.win.destroy()


class DialogueCollage:
    """Saisie de réponses : collage de colonnes, ou lecture d'un fichier texte / CSV."""

    def __init__(self, famille):
        import tkinter as tk
        from tkinter import ttk, font as tkfont
        self.fam = famille
        self.win = tk.Toplevel(famille.app.root)
        self.win.title(f"{TITRE} — saisir des réponses")
        self.win.transient(famille.app.root)
        cadre = ttk.Frame(self.win, padding=12)
        cadre.pack(fill="both", expand=True)
        ttk.Label(cadre, wraplength=560, justify="left",
                  text="Coller ici une colonne par réponse (un essai par ligne). Une première ligne de noms est facultative : "
                       "sans noms, les valeurs vont aux réponses du plan, dans l'ordre ; avec des noms, une réponse de même nom est remplacée "
                       "et toute autre est créée. Un plan exporté puis complété (colonnes d'ordre et facteurs conservées) peut aussi être collé ou ouvert "
                       "tel quel : les lignes sont rattachées aux essais par l'ordre standard.").pack(anchor="w")
        self.v_ordre = tk.StringVar(value="execution")
        ligne = ttk.Frame(cadre)
        ligne.pack(anchor="w", pady=6)
        ttk.Label(ligne, text="Ordre des lignes :").pack(side="left")
        ttk.Radiobutton(ligne, text="ordre d'exécution", variable=self.v_ordre, value="execution").pack(side="left", padx=6)
        ttk.Radiobutton(ligne, text="ordre standard", variable=self.v_ordre, value="standard").pack(side="left", padx=6)
        self.texte = tk.Text(cadre, width=70, height=14, font=tkfont.nametofont("TkFixedFont"), undo=True)
        self.texte.pack(fill="both", expand=True)
        ajouter_menu_edition(self.texte)
        self.texte.bind("<Control-a>", lambda e: (self.texte.tag_add("sel", "1.0", "end-1c"), "break")[1])
        barre = ttk.Frame(cadre)
        barre.pack(fill="x", pady=(8, 0))
        ttk.Button(barre, text="Coller", command=self.coller_presse_papiers).pack(side="left", padx=(0, 6))
        ttk.Button(barre, text="Ouvrir un fichier…", command=self.ouvrir).pack(side="left")
        ttk.Button(barre, text="Valider", command=self.valider).pack(side="right")
        ttk.Button(barre, text="Annuler", command=self.win.destroy).pack(side="right", padx=6)
        self.win.bind("<Escape>", lambda e: self.win.destroy())
        _placer_fenetre(self.win, famille.app.root, 620)
        self.texte.focus_set()

    def coller_presse_papiers(self):
        """Remplace le contenu de la zone par le presse-papiers (colonne copiée depuis un tableur, par exemple)."""
        from tkinter import messagebox
        try:
            texte = self.win.clipboard_get()
        except Exception:
            messagebox.showinfo(TITRE, "Le presse-papiers ne contient pas de texte.", parent=self.win)
            return
        self.texte.delete("1.0", "end")
        self.texte.insert("1.0", texte)

    def ouvrir(self):
        from tkinter import filedialog, messagebox
        chemin = filedialog.askopenfilename(parent=self.win, title="Ouvrir un fichier de réponses",
                                            filetypes=[("Texte, CSV et classeur", "*.txt *.csv *.tsv *.dat *.xlsx"), ("Tous les fichiers", "*.*")])
        if not chemin:
            return
        try:
            texte = lire_fichier_texte(chemin, self.win)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e), parent=self.win)
            return
        if texte is None:
            return
        self.texte.delete("1.0", "end")
        self.texte.insert("1.0", texte)

    def valider(self):
        from tkinter import messagebox
        try:
            self.fam.integrer_reponses(self.texte.get("1.0", "end"), self.v_ordre.get() == "standard")
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e), parent=self.win)
            return
        self.win.destroy()

# =============================================================================
#  Interface — une famille de plans (criblage, factoriel, Taguchi, surface, mélange)
# =============================================================================
FAMILLES = {
    "criblage": {"titre": "1. Criblage", "nmin": 2, "nmax": 31, "defaut": 5, "mot_n": "Nombre de facteurs", "mot_f": "Facteurs", "nom": "Facteur"},
    "factoriel": {"titre": "2. Factoriel", "nmin": 2, "nmax": 11, "defaut": 3, "mot_n": "Nombre de facteurs", "mot_f": "Facteurs", "nom": "Facteur"},
    "taguchi": {"titre": "3. Taguchi", "nmin": 2, "nmax": 31, "defaut": 4, "mot_n": "Nombre de facteurs", "mot_f": "Facteurs", "nom": "Facteur"},
    "surface": {"titre": "4. Surface", "nmin": 2, "nmax": 7, "defaut": 3, "mot_n": "Nombre de facteurs", "mot_f": "Facteurs", "nom": "Facteur"},
    "melange": {"titre": "5. Mélange", "nmin": 2, "nmax": 10, "defaut": 3, "mot_n": "Nombre de composants", "mot_f": "Composants", "nom": "Composant"},
}
MODELES = {
    "criblage": [("Effets principaux", "ordre1"), ("Effets principaux et interactions à 2 facteurs", "ordre2")],
    "factoriel": [("Effets principaux", "ordre1"), ("Jusqu'aux interactions à 2 facteurs", "ordre2"),
                  ("Jusqu'aux interactions à 3 facteurs", "ordre3"), ("Jusqu'aux interactions à 4 facteurs", "ordre4")],
    "surface": [("Linéaire", "lineaire"), ("Linéaire et interactions à 2 facteurs", "interactions"), ("Quadratique complet", "quadratique")],
    "melange": [("Linéaire", "lineaire"), ("Quadratique", "quadratique"), ("Cubique spécial", "cubique_special"), ("Cubique complet", "cubique")],
}
MODELES_3N = [("Linéaire", "lineaire"), ("Linéaire et interactions à 2 facteurs", "interactions"), ("Linéaire et carrés (effets quadratiques)", "lineaire_carre"),
              ("Quadratique complet (carrés et interactions à 2 facteurs)", "quadratique")]
TYPE_3N = "Plan complet à 2 et 3 niveaux"
MODELE_DEFAUT = {"criblage": "ordre1", "factoriel": "ordre2", "surface": "quadratique", "melange": "quadratique"}
TYPES_RSB = [("Plus grand est meilleur", "plus_grand"), ("Plus petit est meilleur", "plus_petit"),
             ("Cible nominale (moyenne et dispersion)", "nominal_1"), ("Cible nominale (dispersion seule)", "nominal_2")]
BUTS = [("Maximiser", "max"), ("Minimiser", "min"), ("Atteindre une cible", "cible")]
DIFFICULTES = [("Facile", 1), ("Moyen", 2), ("Difficile", 3)]       # difficulté de changer le niveau d'un facteur (plan de Taguchi)
TABLEAUX_TAGUCHI = ["L4", "L8", "L9", "L12", "L16", "L18", "L25", "L27", "L32"]
TYPES_SURFACE = [("Composite centré circonscrit (CCC)", "ccc"), ("Composite centré à faces centrées (CCF)", "ccf"),
                 ("Composite centré inscrit (CCI)", "cci"), ("Box-Behnken (3 à 5 facteurs)", "bb")]
ALPHAS = [("Rotatable", "rotatable"), ("Orthogonal", "orthogonal"), ("Valeur personnalisée", "personnalise")]
TYPES_MELANGE = [("Réseau simplexe", "reseau"), ("Centroïde simplexe", "centroide"), ("Sommets extrêmes (bornes sur les composants)", "sommets")]
TYPES_GRAPHE = [("Lignes de niveau", "contour"), ("Surface en 3D", "surface"), ("Les deux", "les_deux")]


def lettre(i):
    return chr(65 + i) if i < 26 else str(i + 1)


def code_de(libelle_, liste):
    return dict(liste).get(libelle_, liste[0][1])


def libelle_de(code, liste):
    return next((l for l, c in liste if c == code), liste[0][0])


class Famille:
    def __init__(self, app, cle):
        tk = app.tk
        self.app, self.cle, self.cfg = app, cle, FAMILLES[cle]
        self.plan = None
        self.zones = {}
        self.lignes_fact = []
        self.interactions = []
        self.dernier_optimum = None
        self.v_nb = tk.StringVar(value=str(self.cfg["defaut"]))
        self.opt = {"rep": tk.StringVar(value="1"), "centres": tk.StringVar(value="0"), "blocs": tk.StringVar(value="1"), "alea": tk.BooleanVar(value=True), "graine": tk.StringVar(),
                    "methode": tk.StringVar(), "nb_essais": tk.StringVar(value="Automatique"), "type": tk.StringVar(), "fraction": tk.StringVar(),
                    "gens": tk.StringVar(), "tableau": tk.StringVar(value="Automatique"), "nrep": tk.StringVar(value="3"),
                    "alpha_mode": tk.StringVar(value=ALPHAS[0][0]), "alpha": tk.StringVar(), "degre": tk.StringVar(value="2"),
                    "axiaux": tk.BooleanVar(value=False), "aretes": tk.BooleanVar(value=False), "faces": tk.BooleanVar(value=False)}
        if cle == "criblage":
            self.opt["methode"].set("Plackett-Burman")
        if cle == "factoriel":
            self.opt["type"].set("Plan complet")
        if cle == "surface":
            self.opt["type"].set(TYPES_SURFACE[0][0])
            self.opt["centres"].set("")
        if cle == "melange":
            self.opt["type"].set(TYPES_MELANGE[0][0])
            self.opt["centres"].set("1")
        self.v_rep = tk.StringVar()
        modeles = MODELES.get(cle)
        self.v_modele = tk.StringVar(value=libelle_de(MODELE_DEFAUT.get(cle), modeles) if modeles else "")
        self.v_reduire = tk.BooleanVar(value=False)
        self.v_pseudo = tk.BooleanVar(value=True)
        self.v_rsb = tk.StringVar(value=TYPES_RSB[0][0])
        self.v_regroup = tk.BooleanVar(value=True)
        self.v_nconf = tk.StringVar(value="3")
        self.v_edit = tk.StringVar()
        self.v_ordre = tk.StringVar(value="Ordre d'exécution")
        self.v_ax, self.v_ay, self.v_graphe = tk.StringVar(), tk.StringVar(), tk.StringVar(value=TYPES_GRAPHE[0][0])
        self.v_ca, self.v_cb, self.v_cc = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.fixes_vars, self.prev_vars, self.optim_lignes = {}, {}, {}
        self.frac_options = []

    # ------------------------------------------------------------------ construction
    def construire(self, parent):
        ttk = self.app.ttk
        self.nb = ttk.Notebook(parent)
        self._page_plan(self.nb)
        self._page_analyse(self.nb)
        if self.cle in ("factoriel", "surface", "melange"):
            self._page_surfaces(self.nb)
        self._page_prevision(self.nb)
        self._maj_nb()
        return self.nb

    def _zone(self, parent, nom):
        z = ZoneResultat(parent, self.app, self, nom)
        z.frame.pack(fill="both", expand=True, padx=6, pady=(0, 6))
        self.zones[nom] = z
        self.app.zones.append(z)
        return z

    # ------------------------------------------------------------------ page 1 : plan
    def _page_plan(self, nb):
        ttk = self.app.ttk
        f = ttk.Frame(nb)
        nb.add(f, text="1. Plan")
        pan = ttk.PanedWindow(f, orient="horizontal")
        pan.pack(fill="both", expand=True, padx=6, pady=6)
        gauche, droite = ttk.Frame(pan), ttk.Frame(pan)
        pan.add(gauche, weight=2)
        pan.add(droite, weight=5)
        self._definition(gauche)
        self._tableau(droite)
        self._pan_plan, self._gauche_plan = pan, gauche
        self._elargir_gauche(initial=True)

    def _elargir_gauche(self, initial=False, essai=0):
        """Donne au volet de gauche (facteurs et options) au moins la largeur dont son contenu a besoin ; ne le rétrécit jamais ensuite."""
        pan = getattr(self, "_pan_plan", None)
        if pan is None:
            return
        try:
            pan.update_idletasks()
            total = pan.winfo_width()
            if total < 200:
                raise ValueError("zone non affichée")
            besoin = max(self._gauche_plan.winfo_reqwidth(), self.defil.interieur.winfo_reqwidth() + 44) + 14
            cible = min(max(besoin, int(total * 0.36) if initial else 0), int(total * 0.62))
            if initial or cible > pan.sashpos(0):
                pan.sashpos(0, cible)
        except Exception:
            if essai < 10:
                pan.after(150, lambda: self._elargir_gauche(initial, essai + 1))

    def _definition(self, parent):
        tk, ttk = self.app.tk, self.app.ttk
        c = self.cfg
        top = ttk.Frame(parent)
        top.pack(fill="x", pady=(0, 4))
        ttk.Label(top, text=c["mot_n"]).pack(side="left")
        sp = ttk.Spinbox(top, from_=c["nmin"], to=c["nmax"], width=4, textvariable=self.v_nb, command=self._maj_nb)
        sp.pack(side="left", padx=6)
        sp.bind("<Return>", lambda e: self._maj_nb())
        sp.bind("<KP_Enter>", lambda e: self._maj_nb())
        sp.bind("<FocusOut>", lambda e: self._maj_nb())
        # boutons puis options réservés en bas AVANT la zone des facteurs (extensible) : ils restent visibles même si la fenêtre est peu haute
        barre = ttk.Frame(parent)
        barre.pack(fill="x", side="bottom", pady=(8, 0))
        ttk.Button(barre, text="Générer le plan", command=self.generer).pack(side="left")
        ttk.Button(barre, text="Effacer le plan", command=self.effacer_plan).pack(side="left", padx=6)
        opts = ttk.LabelFrame(parent, text="Options du plan")
        opts.pack(fill="x", side="bottom", pady=(6, 0))
        getattr(self, "_options_" + self.cle)(opts)
        cadre = ttk.LabelFrame(parent, text=c["mot_f"])
        cadre.pack(fill="both", expand=True)
        self.defil = CadreDefilant(cadre)
        self.defil.frame.pack(fill="both", expand=True, padx=4, pady=4)

    def _lg(self, parent, r, texte, widget, col=0, span=1):
        ttk = self.app.ttk
        ttk.Label(parent, text=texte).grid(row=r, column=col, sticky="e", padx=(6, 4), pady=2)
        widget.grid(row=r, column=col + 1, columnspan=span, sticky="w", pady=2)

    def _commun(self, parent, r, centres=True, repetitions=True, blocs=False):
        ttk = self.app.ttk
        if repetitions:
            self._lg(parent, r, "Répétitions du plan", ttk.Entry(parent, textvariable=self.opt["rep"], width=6))
            r += 1
        if centres:
            self._lg(parent, r, "Points centraux", ttk.Entry(parent, textvariable=self.opt["centres"], width=6))
            if blocs:
                ttk.Button(parent, text="Calculer le nombre…", command=self.calculer_centres).grid(row=r, column=2, padx=6, sticky="w")
            r += 1
        if blocs:
            self._lg(parent, r, "Blocs", ttk.Entry(parent, textvariable=self.opt["blocs"], width=6))
            ttk.Label(parent, text="1 = absence de blocs", foreground="#666666").grid(row=r, column=2, sticky="w", padx=6)
            r += 1
        ttk.Checkbutton(parent, text="Ordre d'exécution aléatoire", variable=self.opt["alea"]).grid(row=r, column=0, columnspan=3, sticky="w", padx=6, pady=2)
        self._lg(parent, r + 1, "Graine (facultatif)", ttk.Entry(parent, textvariable=self.opt["graine"], width=8))
        return r + 2

    def _options_criblage(self, p):
        ttk = self.app.ttk
        cb = ttk.Combobox(p, textvariable=self.opt["methode"], state="readonly", width=24, values=["Plackett-Burman", "Fractionnaire 2^(k−p)"])
        self._lg(p, 0, "Méthode", cb, span=2)
        cb.bind("<<ComboboxSelected>>", lambda e: self._etat_options())
        self.cb_essais = ttk.Combobox(p, textvariable=self.opt["nb_essais"], state="readonly", width=12, values=["Automatique", "8", "12", "16", "20", "24", "32"])
        self._lg(p, 1, "Essais (Plackett-Burman)", self.cb_essais)
        self.cb_frac = ttk.Combobox(p, textvariable=self.opt["fraction"], state="readonly", width=38)
        self._lg(p, 2, "Fraction", self.cb_frac, span=2)
        self.cb_frac.bind("<<ComboboxSelected>>", lambda e: self._choisir_fraction())
        ttk.Button(p, text="Table des plans…", command=self.ouvrir_table_plans).grid(row=4, column=2, padx=6, sticky="w")
        self.ent_gens = ttk.Entry(p, textvariable=self.opt["gens"], width=38)
        self._lg(p, 3, "Générateurs", self.ent_gens, span=2)
        self._commun(p, 4, blocs=True)

    def _options_factoriel(self, p):
        ttk = self.app.ttk
        cb = ttk.Combobox(p, textvariable=self.opt["type"], state="readonly", width=30, values=["Plan complet", "Plan fractionnaire", TYPE_3N])
        self._lg(p, 0, "Type", cb, span=2)
        cb.bind("<<ComboboxSelected>>", lambda e: self._etat_options())
        self.cb_frac = ttk.Combobox(p, textvariable=self.opt["fraction"], state="readonly", width=38)
        self._lg(p, 1, "Fraction", self.cb_frac, span=2)
        self.cb_frac.bind("<<ComboboxSelected>>", lambda e: self._choisir_fraction())
        ttk.Button(p, text="Table des plans…", command=self.ouvrir_table_plans).grid(row=3, column=2, padx=6, sticky="w")
        self.ent_gens = ttk.Entry(p, textvariable=self.opt["gens"], width=38)
        self._lg(p, 2, "Générateurs", self.ent_gens, span=2)
        self._commun(p, 3, blocs=True)

    def _options_taguchi(self, p):
        ttk = self.app.ttk
        self.cb_tab = ttk.Combobox(p, textvariable=self.opt["tableau"], state="readonly", width=14, values=["Automatique"] + TABLEAUX_TAGUCHI)
        self._lg(p, 0, "Tableau orthogonal", self.cb_tab)
        self._lg(p, 1, "Colonnes de réponses", ttk.Spinbox(p, from_=1, to=20, width=4, textvariable=self.opt["nrep"]))
        ttk.Label(p, text="(répétitions ou conditions de bruit)", foreground="#666666").grid(row=1, column=2, sticky="w")
        cad = ttk.LabelFrame(p, text="Interactions à étudier")
        cad.grid(row=2, column=0, columnspan=3, sticky="ew", padx=6, pady=4)
        self.v_ia, self.v_ib = self.app.tk.StringVar(), self.app.tk.StringVar()
        self.cb_ia = ttk.Combobox(cad, textvariable=self.v_ia, state="readonly", width=14, postcommand=lambda: self._maj_noms_inter())
        self.cb_ib = ttk.Combobox(cad, textvariable=self.v_ib, state="readonly", width=14, postcommand=lambda: self._maj_noms_inter())
        self.cb_ia.grid(row=0, column=0, padx=3, pady=3)
        ttk.Label(cad, text="×").grid(row=0, column=1)
        self.cb_ib.grid(row=0, column=2, padx=3)
        ttk.Button(cad, text="Ajouter", command=self.ajouter_interaction).grid(row=0, column=3, padx=3)
        self.liste_inter = self.app.tk.Listbox(cad, height=3, width=34, exportselection=False)
        self.liste_inter.grid(row=1, column=0, columnspan=3, sticky="ew", padx=3, pady=3)
        ttk.Button(cad, text="Retirer", command=self.retirer_interaction).grid(row=1, column=3, padx=3)
        self.v_note_inter = self.app.tk.StringVar()
        ttk.Label(cad, textvariable=self.v_note_inter, foreground="#666666", wraplength=420, justify="left").grid(row=2, column=0, columnspan=4, sticky="w", padx=3)
        self._commun(p, 3, centres=False, repetitions=False)

    def _options_surface(self, p):
        ttk = self.app.ttk
        cb = ttk.Combobox(p, textvariable=self.opt["type"], state="readonly", width=38, values=[l for l, _ in TYPES_SURFACE])
        self._lg(p, 0, "Type de plan", cb, span=2)
        cb.bind("<<ComboboxSelected>>", lambda e: self._etat_options())
        self.cb_alpha = ttk.Combobox(p, textvariable=self.opt["alpha_mode"], state="readonly", width=24, values=[l for l, _ in ALPHAS])
        self._lg(p, 1, "Distance axiale α (CCC)", self.cb_alpha, span=2)
        self.cb_alpha.bind("<<ComboboxSelected>>", lambda e: self._etat_options())
        self.ent_alpha = ttk.Entry(p, textvariable=self.opt["alpha"], width=8)
        self._lg(p, 2, "Valeur de α", self.ent_alpha)
        ttk.Label(p, text="Points centraux : vide = valeur usuelle.", foreground="#666666").grid(row=3, column=0, columnspan=3, sticky="w", padx=6)
        self._commun(p, 4)
        self._etat_options()

    def _options_melange(self, p):
        ttk = self.app.ttk
        cb = ttk.Combobox(p, textvariable=self.opt["type"], state="readonly", width=42, values=[l for l, _ in TYPES_MELANGE])
        self._lg(p, 0, "Type de plan", cb, span=2)
        cb.bind("<<ComboboxSelected>>", lambda e: self._etat_options())
        self.sp_degre = ttk.Spinbox(p, from_=1, to=4, width=4, textvariable=self.opt["degre"])
        self._lg(p, 1, "Degré du réseau", self.sp_degre)
        self.ck_ar = ttk.Checkbutton(p, text="Milieux des arêtes", variable=self.opt["aretes"])
        self.ck_fa = ttk.Checkbutton(p, text="Centres des faces", variable=self.opt["faces"])
        self.ck_ar.grid(row=2, column=0, columnspan=3, sticky="w", padx=6)
        self.ck_fa.grid(row=3, column=0, columnspan=3, sticky="w", padx=6)
        ttk.Checkbutton(p, text="Points axiaux", variable=self.opt["axiaux"]).grid(row=4, column=0, columnspan=3, sticky="w", padx=6)
        self._lg(p, 5, "Points centraux", ttk.Entry(p, textvariable=self.opt["centres"], width=6))
        self._lg(p, 6, "Répétitions du plan", ttk.Entry(p, textvariable=self.opt["rep"], width=6))
        ttk.Checkbutton(p, text="Ordre d'exécution aléatoire", variable=self.opt["alea"]).grid(row=7, column=0, columnspan=3, sticky="w", padx=6)
        self._lg(p, 8, "Graine (facultatif)", ttk.Entry(p, textvariable=self.opt["graine"], width=8))
        self._etat_options()

    def _etat_fraction(self, actif):
        """Fraction et générateurs : actifs seulement pour un plan fractionnaire ; sinon grisés et vides (pour ne pas afficher un nombre d'essais
        qui contredit celui du plan choisi)."""
        for w in (self.cb_frac, self.ent_gens):
            try:
                w.configure(state=("readonly" if w is self.cb_frac else "normal") if actif else "disabled")
            except Exception:
                pass
        if actif:
            if not self.opt["fraction"].get() and hasattr(self, "v_nb"):
                self._calculer_fractions()
        else:
            self.opt["fraction"].set("")
            self.opt["gens"].set("")

    def _etat_options(self):
        def etat(w, actif):
            try:
                w.configure(state=("readonly" if isinstance(w, self.app.ttk.Combobox) else "normal") if actif else "disabled")
            except Exception:
                pass
        if self.cle == "criblage":
            pb = self.opt["methode"].get().startswith("Plackett")
            etat(self.cb_essais, pb)
            self._etat_fraction(not pb)
        elif self.cle == "factoriel":
            fr = self.opt["type"].get() == "Plan fractionnaire"
            self._etat_fraction(fr)
            for ck in getattr(self, "cks_n3", []):
                etat(ck, self.opt["type"].get() != "Plan fractionnaire")
        elif self.cle == "surface":
            ccc = code_de(self.opt["type"].get(), TYPES_SURFACE) == "ccc"
            etat(self.cb_alpha, ccc)
            etat(self.ent_alpha, ccc and code_de(self.opt["alpha_mode"].get(), ALPHAS) == "personnalise")
        elif self.cle == "melange":
            t = code_de(self.opt["type"].get(), TYPES_MELANGE)
            etat(self.sp_degre, t == "reseau")
            etat(self.ck_ar, t == "sommets")
            etat(self.ck_fa, t == "sommets")

    def _maj_fractions(self):
        self._calculer_fractions()
        self._etat_options()

    def _calculer_fractions(self):
        if self.cle not in ("criblage", "factoriel"):
            return
        try:
            k = int(self.v_nb.get())
        except ValueError:
            return
        opts = options_fractions(k)
        self.frac_options = opts
        self.cb_frac.configure(values=[l for l, _ in opts])
        if opts:
            if self.opt["fraction"].get() not in [l for l, _ in opts]:
                self.opt["fraction"].set(opts[0][0])
            self._choisir_fraction()
        else:
            self.opt["fraction"].set("")
            self.opt["gens"].set("")

    def ouvrir_table_plans(self):
        DialogueTablePlans(self)

    def appliquer_choix_table(self, k, gens):
        """Reporte dans le formulaire un choix de la table (nombre de facteurs, plan complet ou fraction de générateurs donnés)."""
        if self.cle == "criblage" and gens is None:       # plan complet : relève de l'onglet Factoriel
            fam = self.app.familles["factoriel"]
            fam.appliquer_choix_table(k, None)
            self.app.nb.select(self.app.cadres["factoriel"])
            self.app.statut(f"Plan complet à {k} facteurs : onglet Factoriel.")
            return
        if self.cle == "criblage":
            self.opt["methode"].set("Fractionnaire 2^(k−p)")
        elif gens is None:
            self.opt["type"].set("Plan complet")
        else:
            self.opt["type"].set("Plan fractionnaire")
        self.v_nb.set(str(k))
        self._maj_nb()
        if gens is not None:
            for l, g in getattr(self, "frac_options", []):
                if g == gens:
                    self.opt["fraction"].set(l)
                    break
            self._choisir_fraction()
        self._etat_options()
        self.app.statut(f"Plan choisi : {k} facteurs" + ("." if gens is None else f", générateurs {' ; '.join(gens)}."))

    def _choisir_fraction(self):
        for l, g in self.frac_options:
            if l == self.opt["fraction"].get():
                self.opt["gens"].set(" ; ".join(g))
                return

    # ------------------------------------------------------------------ facteurs
    def _maj_nb(self):
        try:
            n = int(float(self.v_nb.get()))
        except ValueError:
            n = self.cfg["defaut"]
        n = max(self.cfg["nmin"], min(self.cfg["nmax"], n))
        self.v_nb.set(str(n))
        tk = self.app.tk
        while len(self.lignes_fact) < n:
            i = len(self.lignes_fact)
            m = self.cle == "melange"
            self.lignes_fact.append({"nom": tk.StringVar(value=f"{self.cfg['nom']} {lettre(i)}"), "a": tk.StringVar(value="0" if m else ""),
                                     "b": tk.StringVar(value="1" if m else ""), "niv": tk.StringVar(), "n3": tk.BooleanVar(value=False),
                                     "dif": tk.StringVar(value=DIFFICULTES[0][0])})
        del self.lignes_fact[n:]
        self._dessiner_facteurs()
        self._maj_fractions()
        if self.cle == "taguchi":
            self.interactions = [t for t in self.interactions if max(t) < n]
            self._maj_liste_inter()

    def _dessiner_facteurs(self):
        self._dessiner_facteurs_sans_largeur()
        try:
            self.defil.frame.after_idle(self._elargir_gauche)
        except Exception:
            pass

    def _dessiner_facteurs_sans_largeur(self):
        ttk = self.app.ttk
        inner = self.defil.interieur
        for w in inner.winfo_children():
            w.destroy()
        if self.cle == "taguchi":
            ent = ["", "Nom", "Niveaux (séparés par des points-virgules)", "Changement du niveau"]
        elif self.cle == "melange":
            ent = ["", "Nom", "Borne basse", "Borne haute"]
        else:
            ent = ["", "Nom", "Niveau bas", "Niveau haut"]
            if self.cle == "factoriel":
                ent.append("3 niv.")
            elif self.cle == "surface":
                ent.append("Milieu (calculé)")
        self.cks_n3 = []
        for j, t in enumerate(ent):
            ttk.Label(inner, text=t, font=("TkDefaultFont", 9, "bold")).grid(row=0, column=j, padx=3, pady=(2, 4), sticky="w")
        for i, v in enumerate(self.lignes_fact):
            ttk.Label(inner, text=lettre(i), width=3).grid(row=i + 1, column=0, padx=3, pady=1)
            ttk.Entry(inner, textvariable=v["nom"], width=18).grid(row=i + 1, column=1, padx=3, pady=1)
            if self.cle == "taguchi":
                ttk.Entry(inner, textvariable=v["niv"], width=26).grid(row=i + 1, column=2, padx=3, pady=1)
                ttk.Combobox(inner, textvariable=v["dif"], state="readonly", width=9, values=[l for l, _ in DIFFICULTES]).grid(row=i + 1, column=3, padx=3, pady=1)
            else:
                ttk.Entry(inner, textvariable=v["a"], width=10).grid(row=i + 1, column=2, padx=3, pady=1)
                ttk.Entry(inner, textvariable=v["b"], width=10).grid(row=i + 1, column=3, padx=3, pady=1)
                if self.cle == "surface":
                    mid = self.app.tk.StringVar()

                    def maj(*_a, v=v, mid=mid):
                        try:
                            mid.set(fmt_nombre((lire_nombre(v["a"].get()) + lire_nombre(v["b"].get())) / 2, 8))
                        except (ErreurDOE, TypeError):
                            mid.set("")
                    for cle_v in ("a", "b"):
                        v[cle_v].trace_add("write", maj)
                    maj()
                    ttk.Label(inner, textvariable=mid, width=12, anchor="w", foreground="#555555").grid(row=i + 1, column=4, padx=3, pady=1, sticky="w")
                if self.cle == "factoriel":
                    ck = ttk.Checkbutton(inner, variable=v["n3"], command=self._cocher_3_niveaux)
                    ck.grid(row=i + 1, column=4, padx=3, pady=1)
                    self.cks_n3.append(ck)
        if self.cle == "factoriel":
            for ck in self.cks_n3:
                ck.configure(state="disabled" if self.opt["type"].get() == "Plan fractionnaire" else "normal")

    def _cocher_3_niveaux(self):
        """Cocher « 3 niveaux » bascule le type sur le plan à 2 et 3 niveaux ; tout décocher revient au plan complet."""
        if self.cle != "factoriel":
            return
        une = any(v["n3"].get() for v in self.lignes_fact)
        if une and self.opt["type"].get() != TYPE_3N:
            self.opt["type"].set(TYPE_3N)
        elif not une and self.opt["type"].get() == TYPE_3N:
            self.opt["type"].set("Plan complet")
        self._etat_options()

    def _collecter(self):
        """Définition des facteurs saisis -> liste de dict pour R ; contrôles de saisie."""
        res, vus = [], set()
        for i, v in enumerate(self.lignes_fact):
            nom = v["nom"].get().strip()
            if not nom:
                raise ErreurDOE(f"Le nom du {self.cfg['nom'].lower()} {lettre(i)} est vide.")
            if nom in vus:
                raise ErreurDOE(f"Le nom « {nom} » est utilisé plusieurs fois.")
            if nom.lower() in RESERVES or any(ch in nom for ch in '",;\n\t'):
                raise ErreurDOE(f"Le nom « {nom} » n'est pas permis (nom réservé, virgule, point-virgule ou guillemet).")
            vus.add(nom)
            a, b = v["a"].get().strip(), v["b"].get().strip()
            if self.cle == "taguchi":
                brut = v["niv"].get().strip()
                niv = [x.strip() for x in (brut.split(";") if ";" in brut else brut.split())] if brut else []
                niv = [x for x in niv if x]
                if len(niv) < 2:
                    raise ErreurDOE(f"« {nom} » : saisir au moins 2 niveaux, séparés par des points-virgules.")
                if len(niv) == 4 or len(niv) > 5:
                    raise ErreurDOE(f"« {nom} » : 2, 3 ou 5 niveaux sont pris en charge.")
                if len(set(niv)) != len(niv):
                    raise ErreurDOE(f"« {nom} » : les niveaux doivent être différents.")
                res.append({"nom": nom, "niveaux": niv, "difficulte": code_de(v["dif"].get(), DIFFICULTES) if v["dif"].get() else 1})
            elif self.cle == "melange":
                lo, hi = lire_nombre(a or "0", f"la borne basse de « {nom} »"), lire_nombre(b or "1", f"la borne haute de « {nom} »")
                if lo < 0 or hi > 1 or lo > hi:
                    raise ErreurDOE(f"« {nom} » : les bornes doivent vérifier 0 ≤ borne basse ≤ borne haute ≤ 1.")
                res.append({"nom": nom, "bas": lo, "haut": hi})
            else:
                if not a or not b:
                    raise ErreurDOE(f"« {nom} » : saisir le niveau bas et le niveau haut.")
                if est_nombre(a) and est_nombre(b):
                    lo, hi = lire_nombre(a), lire_nombre(b)
                    if lo >= hi:
                        raise ErreurDOE(f"« {nom} » : le niveau bas doit être inférieur au niveau haut.")
                    d = {"nom": nom, "type": "num", "bas": lo, "haut": hi}
                    if self.cle == "factoriel" and self.opt["type"].get() == TYPE_3N and v["n3"].get():
                        d["nb_niveaux"] = 3                          # niveau bas, milieu (calculé), niveau haut
                    res.append(d)
                else:
                    if self.cle == "factoriel" and self.opt["type"].get() == TYPE_3N and v["n3"].get():
                        raise ErreurDOE(f"« {nom} » : un facteur à 3 niveaux doit être quantitatif (niveaux bas et haut numériques ; le milieu est calculé).")
                    if self.cle == "surface":
                        raise ErreurDOE(f"« {nom} » : un plan de surface exige des facteurs quantitatifs (niveaux numériques).")
                    if a == b:
                        raise ErreurDOE(f"« {nom} » : les 2 niveaux doivent être différents.")
                    res.append({"nom": nom, "type": "cat", "niveaux": [a, b]})
        return res

    def _entier(self, var, nom, minimum=0, vide=None):
        t = var.get().strip()
        if t == "":
            return vide
        v = lire_nombre(t, nom)
        if v is None or v != int(v) or v < minimum:
            raise ErreurDOE(f"{nom} : saisir un entier supérieur ou égal à {minimum}.")
        return int(v)

    def _params_plan(self, facteurs):
        o = self.opt
        graine = lire_nombre(o["graine"].get(), "la graine")
        base = {"aleatoire": bool(o["alea"].get()), "graine": int(graine) if graine is not None else None}
        if self.cle in ("criblage", "factoriel"):
            base.update({"facteurs": facteurs, "repetitions": self._entier(o["rep"], "Répétitions", 1, 1), "points_centraux": self._entier(o["centres"], "Points centraux", 0, 0),
                         "blocs": self._entier(o["blocs"], "Blocs", 1, 1)})
            if self.cle == "criblage":
                if o["methode"].get().startswith("Plackett"):
                    ne = o["nb_essais"].get()
                    base.update({"methode": "pb", "nb_essais": 0 if ne == "Automatique" else int(ne)})
                else:
                    base.update({"methode": "fraction", "generateurs": self._gens()})
                return "plan_criblage", base
            if o["type"].get() == "Plan fractionnaire":
                base.update({"type": "fractionnaire", "generateurs": self._gens()})
            elif o["type"].get() == TYPE_3N:
                if not any(f.get("nb_niveaux") == 3 for f in facteurs):
                    raise ErreurDOE("Cocher « 3 niveaux » pour au moins un facteur (tous les facteurs cochés : plan 3^k ; une partie : plan mixte, par exemple 2 × 3 × 3).")
                base["type"] = "multiniveaux"
            else:
                base["type"] = "complet"
            return "plan_factoriel", base
        if self.cle == "taguchi":
            tab = o["tableau"].get()
            base.update({"facteurs": facteurs, "interactions": [[a + 1, b + 1] for a, b in self.interactions], "tableau": "auto" if tab == "Automatique" else tab})
            self._entier(o["nrep"], "Colonnes de réponses", 1, 1)
            return "plan_taguchi", base
        if self.cle == "surface":
            t = code_de(o["type"].get(), TYPES_SURFACE)
            base.update({"facteurs": facteurs, "type": t, "repetitions": self._entier(o["rep"], "Répétitions", 1, 1)})
            pc = self._entier(o["centres"], "Points centraux", 0, None)
            if pc is not None:
                base["points_centraux"] = pc
            if t == "ccc":
                m = code_de(o["alpha_mode"].get(), ALPHAS)
                base["alpha_mode"] = m
                if m == "personnalise":
                    a = lire_nombre(o["alpha"].get(), "α")
                    if a is None or a <= 0:
                        raise ErreurDOE("Saisir une valeur de α strictement positive.")
                    base["alpha"] = a
            return "plan_surface", base
        t = code_de(o["type"].get(), TYPES_MELANGE)
        base.update({"composants": facteurs, "type": t, "repetitions": self._entier(o["rep"], "Répétitions", 1, 1), "points_centraux": self._entier(o["centres"], "Points centraux", 0, 1),
                     "axiaux": bool(o["axiaux"].get()), "aretes": bool(o["aretes"].get()), "faces": bool(o["faces"].get())})
        if t == "reseau":
            base["degre"] = self._entier(o["degre"], "Degré", 1, 2)
        return "plan_melange", base

    def calculer_centres(self):
        """Ouvre le calcul du nombre de points centraux (puissance du test de courbure) pour le plan défini dans le formulaire."""
        from tkinter import messagebox
        try:
            k = int(float(self.v_nb.get()))
            rep_ = self._entier(self.opt["rep"], "Répétitions", 1, 1)
            blocs = self._entier(self.opt["blocs"], "Blocs", 1, 1)
            if self.cle == "criblage" and self.opt["methode"].get().startswith("Plackett"):
                ne = self.opt["nb_essais"].get()
                n = next((t for t in (8, 12, 16, 20, 24, 32) if t - 1 >= k), 32) if ne == "Automatique" else int(ne)
            elif self.cle == "factoriel" and self.opt["type"].get() == TYPE_3N:
                raise ErreurDOE("Le calcul s'applique aux plans à 2 niveaux : dans un plan à 3 niveaux, la courbure est estimée par les termes quadratiques.")
            elif (self.cle == "criblage") or self.opt["type"].get() == "Plan fractionnaire":
                n = 2 ** (k - len(self._gens()))
            else:
                n = 2 ** k
            p_mod = 1 + k + (k * (k - 1) // 2 if self.cle == "factoriel" else 0) + (blocs - 1)
        except (ErreurDOE, ValueError) as e:
            messagebox.showerror(TITRE, str(e))
            return
        DialogueCentres(self, n * rep_, min(p_mod, n * rep_))

    def _gens(self):
        g = [x.strip() for x in re.split(r"[;,\s]+", self.opt["gens"].get()) if x.strip()]
        if not g:
            raise ErreurDOE("Aucune fraction disponible pour ce nombre de facteurs : saisir les générateurs ou modifier le nombre de facteurs.")
        return g

    # ------------------------------------------------------------------ interactions Taguchi
    def _noms_saisis(self):
        return [v["nom"].get().strip() or f"{self.cfg['nom']} {lettre(i)}" for i, v in enumerate(self.lignes_fact)]

    def _maj_noms_inter(self):
        n = self._noms_saisis()
        self.cb_ia.configure(values=n)
        self.cb_ib.configure(values=n)

    def _maj_liste_inter(self):
        if self.cle != "taguchi" or not hasattr(self, "liste_inter"):
            return
        n = self._noms_saisis()
        self.liste_inter.delete(0, "end")
        for a, b in self.interactions:
            if a < len(n) and b < len(n):
                self.liste_inter.insert("end", f"{n[a]} × {n[b]}")
        self.v_note_inter.set("Plan importé : les interactions de cette liste sont prises en compte par l'analyse (à relancer après modification)."
                              if self._plan_reconstruit() else "")

    def _plan_reconstruit(self):
        return self.cle == "taguchi" and self.plan is not None and bool((self.plan.meta or {}).get("reconstruit"))

    def _synchroniser_interactions(self):
        """Pour un plan de Taguchi importé (colonnes du tableau inconnues), la liste d'interactions du formulaire est celle de l'analyse."""
        if self._plan_reconstruit():
            self.plan.meta["interactions"] = [{"facteurs": [a + 1, b + 1], "colonnes": []} for a, b in self.interactions]

    def ajouter_interaction(self):
        from tkinter import messagebox
        n = self._noms_saisis()
        if self.v_ia.get() not in n or self.v_ib.get() not in n:
            return
        a, b = sorted((n.index(self.v_ia.get()), n.index(self.v_ib.get())))
        if a == b:
            messagebox.showinfo(TITRE, "Choisir 2 facteurs différents.")
            return
        if (a, b) not in self.interactions:
            self.interactions.append((a, b))
        self._synchroniser_interactions()
        self._maj_liste_inter()

    def retirer_interaction(self):
        sel = self.liste_inter.curselection()
        if sel:
            del self.interactions[sel[0]]
            self._synchroniser_interactions()
            self._maj_liste_inter()

    # ------------------------------------------------------------------ génération
    def generer(self):
        from tkinter import messagebox
        try:
            facteurs = self._collecter()
            commande, params = self._params_plan(facteurs)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        if self.plan is not None and any(self.plan.nb_renseignes(r) for r in self.plan.reponses):
            if boite_dialogue(self.app.root, TITRE, "Remplacer le plan actuel ? Les réponses saisies seront perdues.", ("Remplacer", "Annuler"), defaut=1) != 0:
                return
        self.app.lancer_plan(self, commande, params, facteurs)

    def recevoir_plan(self, plan):
        self.plan = plan
        if self.cle == "taguchi":
            for i in range(max(1, int(float(self.opt["nrep"].get() or 1)))):
                plan.ajouter_reponse(f"Y{i + 1}")
        else:
            plan.ajouter_reponse("Y1")
        self.v_rep.set("")
        self.dernier_optimum = None
        self._maj_liste_inter()
        self.afficher_plan()
        self.maj_formulaires()
        self.app.statut(f"Plan généré : {plan.n} essais.")

    def reinitialiser_formulaire(self):
        """Remet les facteurs (nombre, noms, niveaux) et les options de construction à leurs valeurs initiales."""
        o = self.opt
        for cle, val in (("rep", "1"), ("centres", "0"), ("blocs", "1"), ("graine", ""), ("methode", ""), ("nb_essais", "Automatique"), ("type", ""),
                         ("fraction", ""), ("gens", ""), ("tableau", "Automatique"), ("nrep", "3"), ("alpha_mode", ALPHAS[0][0]), ("alpha", ""), ("degre", "2")):
            o[cle].set(val)
        o["alea"].set(True)
        for cle in ("axiaux", "aretes", "faces"):
            o[cle].set(False)
        if self.cle == "criblage":
            o["methode"].set("Plackett-Burman")
        elif self.cle == "factoriel":
            o["type"].set("Plan complet")
        elif self.cle == "surface":
            o["type"].set(TYPES_SURFACE[0][0])
            o["centres"].set("")
        elif self.cle == "melange":
            o["type"].set(TYPES_MELANGE[0][0])
            o["centres"].set("1")
        self.interactions = []
        self.lignes_fact = []
        self.v_nb.set(str(self.cfg["defaut"]))
        self._maj_nb()                               # recrée les lignes de facteurs avec les noms et valeurs par défaut
        if self.cle in ("criblage", "factoriel"):
            self._maj_fractions()
        else:
            self._etat_options()

    def effacer_plan(self, confirmer=True, avec_resultats=False):
        if confirmer and boite_dialogue(self.app.root, TITRE,
                                        "Effacer le plan, les réponses saisies, et réinitialiser les facteurs et options ?"
                                        + ("\nLes résultats de cet onglet seront aussi retirés du rapport." if avec_resultats else ""),
                                        ("Effacer", "Annuler"), defaut=1) != 0:
            return
        if avec_resultats:
            self.app.journal[:] = [e for e in self.app.journal if e.famille is not self]
            self.app._rafraichir_journal()
        self.plan = None
        self.reinitialiser_formulaire()
        self.dernier_optimum = None
        self.afficher_plan()
        self.maj_formulaires()

    # ------------------------------------------------------------------ tableau du plan
    def _tableau(self, parent):
        tk, ttk = self.app.tk, self.app.ttk
        from tkinter import font as tkfont
        b1 = ttk.Frame(parent)
        b1.pack(fill="x")
        ttk.Label(b1, text="Réponse :").pack(side="left")
        self.cb_edit = ttk.Combobox(b1, textvariable=self.v_edit, state="readonly", width=16)
        self.cb_edit.pack(side="left", padx=4)
        ttk.Button(b1, text="Ajouter…", command=self.ajouter_reponse).pack(side="left", padx=2)
        ttk.Button(b1, text="Renommer…", command=self.renommer_reponse).pack(side="left", padx=2)
        ttk.Button(b1, text="Supprimer", command=self.supprimer_reponse).pack(side="left", padx=2)
        b2 = ttk.Frame(parent)
        b2.pack(fill="x", pady=4)
        ttk.Button(b2, text="Saisir / coller des réponses…", command=self.coller).pack(side="left")
        ttk.Button(b2, text="Importer un plan complété…", command=self.importer).pack(side="left", padx=6)
        ttk.Button(b2, text="Exporter (CSV)…", command=self.exporter).pack(side="left", padx=6)
        b3 = ttk.Frame(parent)
        b3.pack(fill="x", pady=(0, 4))
        ttk.Button(b3, text="Copier pour Calc", command=lambda: self.copier_plan("calc")).pack(side="left")
        ttk.Button(b3, text="Copier pour Writer", command=lambda: self.copier_plan("writer")).pack(side="left", padx=6)
        cb = ttk.Combobox(b3, textvariable=self.v_ordre, state="readonly", width=16, values=["Ordre d'exécution", "Ordre standard"])
        cb.pack(side="left", padx=6)
        cb.bind("<<ComboboxSelected>>", lambda e: self.afficher_plan())
        self.lbl_info = ttk.Label(b3, text="Aucun plan.", foreground="#555555")
        self.lbl_info.pack(side="left", padx=6)
        pan = ttk.PanedWindow(parent, orient="vertical")
        pan.pack(fill="both", expand=True)
        corps = ttk.Frame(pan)
        self.arbre = ttk.Treeview(corps, show="headings", height=12)
        ay = ttk.Scrollbar(corps, orient="vertical", command=self.arbre.yview)
        ax = ttk.Scrollbar(corps, orient="horizontal", command=self.arbre.xview)
        self.arbre.configure(yscrollcommand=ay.set, xscrollcommand=ax.set)
        ax.pack(side="bottom", fill="x")
        ay.pack(side="right", fill="y")
        self.arbre.pack(side="left", fill="both", expand=True)
        self.arbre.bind("<Double-1>", self._editer_cellule)
        self.arbre.bind("<Control-v>", lambda e: self._coller_depuis_selection())
        self.arbre.bind("<Control-V>", lambda e: self._coller_depuis_selection())
        self.arbre.bind("<Button-3>", self._menu_tableau)
        if sys.platform == "darwin":
            self.arbre.bind("<Button-2>", self._menu_tableau)
        pan.add(corps, weight=3)
        bas = ttk.Frame(pan)
        self.desc = tk.Text(bas, wrap="word", height=8, state="disabled", padx=8, pady=6, font=tkfont.nametofont("TkFixedFont"), background="white", relief="solid", borderwidth=1)
        sy = ttk.Scrollbar(bas, orient="vertical", command=self.desc.yview)
        self.desc.configure(yscrollcommand=sy.set)
        sy.pack(side="right", fill="y")
        self.desc.pack(side="left", fill="both", expand=True)
        pan.add(bas, weight=1)

    def _ordre_lignes(self):
        idx = list(range(self.plan.n))
        if self.v_ordre.get() == "Ordre standard" and "Ordre_standard" in self.plan.cols:
            idx.sort(key=lambda i: self.plan.cols["Ordre_standard"][i])
        return idx

    def afficher_plan(self):
        a = self.arbre
        a.delete(*a.get_children())
        self.desc.configure(state="normal")
        self.desc.delete("1.0", "end")
        p = self.plan
        if p is None:
            a.configure(columns=())
            self.lbl_info.configure(text="Aucun plan.")
            self.desc.configure(state="disabled")
            self.cb_edit.configure(values=[])
            self.v_edit.set("")
            return
        cols = p.ordre_colonnes()
        a.configure(columns=cols)
        for c in cols:
            a.heading(c, text=c + (" ✎" if c in p.reponses else ""))
            larg = max([len(c) + 3] + [len(fmt_nombre(v, 6)) for v in p.cols[c][:200]])
            a.column(c, width=max(70, min(220, 10 * larg)), anchor="center", stretch=False)
        for i in self._ordre_lignes():
            a.insert("", "end", iid=str(i), values=[fmt_nombre(p.cols[c][i], 6) if p.cols[c][i] is not None else "" for c in cols])
        self.lbl_info.configure(text=f"{p.n} essais — double-clic sur ✎ pour saisir")
        texte = [p.titre, "=" * len(p.titre), ""] + p.lignes
        for nom, t in p.tables.items():
            cl = list(t.keys())
            rows = [list(r) for r in zip(*[_cellules(t[c]) for c in cl])]
            texte += ["", libelle(nom), table_texte(cl, rows, libre=True)]
        self.desc.insert("1.0", "\n".join(texte))
        self.desc.configure(state="disabled")
        self.cb_edit.configure(values=p.reponses)
        if self.v_edit.get() not in p.reponses:
            self.v_edit.set(p.reponses[0] if p.reponses else "")

    def _editer_cellule(self, ev):
        a = self.arbre
        if self.plan is None or a.identify_region(ev.x, ev.y) != "cell":
            return
        iid, col = a.identify_row(ev.y), a.identify_column(ev.x)
        nom = self.plan.ordre_colonnes()[int(col[1:]) - 1]
        if nom not in self.plan.reponses:
            return
        self._ouvrir_editeur(iid, col, nom)

    def _menu_tableau(self, ev):
        """Clic droit sur une cellule de réponse : coller le presse-papiers (colonne ou bloc de cellules copié depuis un tableur) à partir de cette cellule."""
        import tkinter as tk
        a = self.arbre
        if self.plan is None or a.identify_region(ev.x, ev.y) != "cell":
            return
        iid, col = a.identify_row(ev.y), a.identify_column(ev.x)
        nom = self.plan.ordre_colonnes()[int(col[1:]) - 1]
        if nom not in self.plan.reponses:
            return
        a.selection_set(iid)
        menu = tk.Menu(a, tearoff=0)
        menu.add_command(label=f"Coller à partir de cette cellule ({nom})", command=lambda: self._coller_grille(iid, nom))
        menu.add_command(label="Vider cette cellule", command=lambda: self._vider_cellule(iid, nom))
        try:
            menu.tk_popup(ev.x_root, ev.y_root)
        finally:
            menu.grab_release()

    def _vider_cellule(self, iid, nom):
        self.plan.cols[nom][int(iid)] = None
        self.arbre.set(iid, nom, "")

    def _coller_depuis_selection(self):
        """Ctrl+V dans le tableau : colle à partir de la ligne sélectionnée, dans la colonne de la réponse choisie (liste « Réponse »)."""
        from tkinter import messagebox
        if self.plan is None:
            return "break"
        sel = self.arbre.selection()
        nom = self.v_edit.get()
        if not sel or nom not in self.plan.reponses:
            messagebox.showinfo(TITRE, "Sélectionner d'abord une ligne du tableau et choisir la réponse concernée (liste « Réponse »), "
                                       "ou utiliser le clic droit sur une cellule de réponse.")
            return "break"
        self._coller_grille(sel[0], nom)
        return "break"

    def _coller_grille(self, iid, nom, texte=None):
        """Colle des valeurs (une colonne ou un bloc de cellules copié depuis un tableur) à partir de la ligne iid et de la réponse nom ;
        les colonnes suivantes vont aux réponses suivantes du plan, les lignes suivantes aux essais suivants (dans l'ordre affiché)."""
        from tkinter import messagebox
        if texte is None:
            try:
                texte = self.app.root.clipboard_get()
            except Exception:
                messagebox.showinfo(TITRE, "Le presse-papiers ne contient pas de texte.")
                return False
        lignes = [l for l in texte.replace("\r", "").split("\n")]
        while lignes and not lignes[-1].strip():
            lignes.pop()
        if not lignes:
            return False
        rangees = [re.split(r"\t|;", l) if ("\t" in l or ";" in l) else [l] for l in lignes]
        reps = self.plan.reponses
        enfants = list(self.arbre.get_children())
        r0, c0 = enfants.index(iid), reps.index(nom)
        if r0 + len(rangees) > len(enfants):
            messagebox.showerror(TITRE, f"Trop de lignes : {len(rangees)} valeur(s) collée(s) à partir de la ligne sélectionnée, "
                                        f"mais il ne reste que {len(enfants) - r0} essai(s) dans le tableau.")
            return False
        largeur = max(len(r) for r in rangees)
        if c0 + largeur > len(reps):
            messagebox.showerror(TITRE, f"Trop de colonnes : {largeur} colonne(s) collée(s) à partir de « {nom} », "
                                        f"mais il ne reste que {len(reps) - c0} réponse(s) dans le plan (« Ajouter… » permet d'en créer).")
            return False
        valeurs = []
        try:
            for i, r in enumerate(rangees):
                valeurs.append([convertir_reponse(x) for x in r])
        except ErreurDOE as e:
            messagebox.showerror(TITRE, f"Ligne {i + 1} du texte collé : {e}")
            return False
        for i, r in enumerate(valeurs):
            for j, v in enumerate(r):
                rep = reps[c0 + j]
                self.plan.cols[rep][int(enfants[r0 + i])] = v
                self.arbre.set(enfants[r0 + i], rep, "" if v is None else fmt_nombre(v, 6))
        self.maj_formulaires()
        self.app.statut(f"{len(valeurs)} ligne(s) × {largeur} colonne(s) collée(s).")
        return True

    def _ouvrir_editeur(self, iid, col, nom):
        ttk = self.app.ttk
        a = self.arbre
        bbox = a.bbox(iid, col)
        if not bbox:
            return
        x, y, w, h = bbox
        e = ttk.Entry(a, justify="center")
        e.place(x=x, y=y, width=w, height=h)
        i = int(iid)
        v = self.plan.cols[nom][i]
        e.insert(0, "" if v is None else fmt_nombre(v, 10))
        e.select_range(0, "end")
        e.focus_set()
        fait = {"ok": False}

        def valider(suivant=False):
            if fait["ok"]:
                return
            fait["ok"] = True
            try:
                val = convertir_reponse(e.get())
            except ErreurDOE as err:
                from tkinter import messagebox
                e.destroy()
                messagebox.showerror(TITRE, str(err))
                return
            e.destroy()
            self.plan.cols[nom][i] = val
            cols = self.plan.ordre_colonnes()
            a.set(iid, nom, "" if val is None else fmt_nombre(val, 6))
            if suivant:
                enfants = a.get_children()
                k = enfants.index(iid)
                if k + 1 < len(enfants):
                    nxt = enfants[k + 1]
                    a.see(nxt)
                    a.selection_set(nxt)
                    a.after(20, lambda: self._ouvrir_editeur(nxt, col, nom))

        def annuler(_e=None):
            fait["ok"] = True
            e.destroy()
        menu_ouvert = {"oui": False}

        def sortie_focus(_ev):
            if not menu_ouvert["oui"]:
                valider(False)

        def coller(_ev=None):
            """Texte multi-lignes ou multi-colonnes dans le presse-papiers : collage de plusieurs cellules à partir de celle-ci."""
            try:
                t = e.clipboard_get()
            except Exception:
                return None
            if "\n" in t.strip() or "\t" in t:
                fait["ok"] = True
                e.destroy()
                self._coller_grille(iid, nom, t)
                return "break"
            return None
        def touche(ev):
            """Entrée du clavier principal ou du pavé numérique (selon le système, celui-ci peut être transmis sous un autre nom)."""
            if ev.keysym in ("Return", "KP_Enter", "ISO_Enter") or ev.char in ("\r", "\n") or ev.keycode in (13, 104):
                valider(True)
                return "break"
            return None
        e.bind("<Key>", touche)
        e.bind("<Return>", lambda ev: valider(True))
        e.bind("<KP_Enter>", lambda ev: valider(True))
        e.bind("<Escape>", annuler)
        e.bind("<FocusOut>", sortie_focus)
        e.bind("<<Paste>>", coller)
        ajouter_menu_edition(e, avant=lambda: menu_ouvert.update(oui=True), apres=lambda: (menu_ouvert.update(oui=False), e.winfo_exists() and e.focus_set()))

    def _reponse_choisie(self):
        from tkinter import messagebox
        if self.plan is None:
            messagebox.showinfo(TITRE, "Aucun plan.")
            return None
        r = self.v_edit.get()
        if r not in self.plan.reponses:
            messagebox.showinfo(TITRE, "Choisir une réponse dans la liste.")
            return None
        return r

    def ajouter_reponse(self):
        from tkinter import simpledialog, messagebox
        if self.plan is None:
            messagebox.showinfo(TITRE, "Générer d'abord un plan.")
            return
        nom = simpledialog.askstring(TITRE, "Nom de la nouvelle réponse :", initialvalue=self.plan.nom_reponse_libre(), parent=self.app.root)
        if nom is None:
            return
        try:
            n = self.plan.ajouter_reponse(nom)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.v_edit.set(n)
        self.afficher_plan()
        self.maj_formulaires()

    def renommer_reponse(self):
        from tkinter import simpledialog, messagebox
        r = self._reponse_choisie()
        if r is None:
            return
        nom = simpledialog.askstring(TITRE, f"Nouveau nom de « {r} » :", initialvalue=r, parent=self.app.root)
        if nom is None:
            return
        try:
            self.plan.renommer_reponse(r, nom.strip())
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.v_edit.set(nom.strip())
        self.afficher_plan()
        self.maj_formulaires()

    def supprimer_reponse(self):
        r = self._reponse_choisie()
        if r is None:
            return
        if len(self.plan.reponses) == 1 and boite_dialogue(self.app.root, TITRE, "C'est la seule réponse du plan. La supprimer quand même ?", ("Supprimer", "Annuler"), defaut=1) != 0:
            return
        self.plan.supprimer_reponse(r)
        self.v_edit.set("")
        self.afficher_plan()
        self.maj_formulaires()

    def coller(self):
        from tkinter import messagebox
        if self.plan is None:
            messagebox.showinfo(TITRE, "Générer d'abord un plan.")
            return
        DialogueCollage(self)

    def _confirmer_rapport(self):
        """Avant un import de données : le rapport en cours (résultats, titre, auteur, conclusions) est conservé ou effacé au choix.
        Retourne False si l'utilisateur annule."""
        app = self.app
        meta = app._meta_rapport()
        if not (app.journal or meta["conclusion"] or meta["auteur"]):
            return True
        rep = boite_dialogue(app.root, TITRE,
                             "L'import remplace les données : les résultats actuels seront effacés.\n\n"
                             "Le rapport en cours contient des informations"
                             + (f" ({len(app.journal)} résultat(s))" if app.journal else "") + ".\n"
                             "Que faire des résultats,... conclusions ?",
                             ("Conserver le rapport", "Effacer le rapport", "Annuler"), defaut=0)
        if rep == 2 or rep not in (0, 1):
            return False
        if rep == 1:
            app.journal.clear()
            app._rafraichir_journal()
            app._fixer_meta_rapport({})
        return True

    def integrer_reponses(self, texte, ordre_standard):
        if not self._confirmer_rapport():
            return
        try:
            ncol = integrer_reponses(self.plan, texte, ordre_standard)
        except ErreurPlanDifferent as e:
            self._proposer_remplacement(texte, str(e))
            return
        self.afficher_plan()
        self.maj_formulaires()
        self.app.statut(f"{ncol} colonne(s) de réponses enregistrée(s).")

    def importer(self):
        """Réintègre un plan exporté en CSV puis complété (réponses ajoutées dans une ou plusieurs colonnes) ; si le fichier décrit un autre plan
        (autres facteurs, autres essais), propose de remplacer le plan actuel par celui du fichier."""
        from tkinter import filedialog, messagebox
        chemin = filedialog.askopenfilename(parent=self.app.root, title="Importer le plan complété",
                                            filetypes=[("CSV, texte et classeur", "*.csv *.txt *.tsv *.xlsx"), ("Tous les fichiers", "*.*")])
        if not chemin:
            return
        try:
            texte = lire_fichier_texte(chemin, self.app.root)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        if texte is None:
            return
        self._importer_texte(texte)

    def _importer_texte(self, texte):
        from tkinter import messagebox
        if not self._confirmer_rapport():
            return
        try:
            reconstruit = self.plan is None
            plan = self.plan
            if reconstruit:
                plan = plan_depuis_csv(self.cle, [v["nom"].get().strip() for v in self.lignes_fact], texte)
            noms, remarques = importer_plan_csv(plan, texte)
        except ErreurPlanDifferent as e:
            self._proposer_remplacement(texte, str(e))
            return
        except (ErreurDOE, OSError) as e:
            messagebox.showerror(TITRE, str(e))
            return
        self._finir_import(plan, noms, remarques, reconstruit, texte)

    def _proposer_remplacement(self, texte, motif):
        """Le fichier décrit un autre plan que celui affiché : remplacement du plan par celui du fichier (après confirmation)."""
        from tkinter import messagebox
        if boite_dialogue(self.app.root, TITRE, motif + "\n\nRemplacer le plan actuel (facteurs, essais et réponses saisies) par celui du fichier ?",
                          ("Remplacer", "Annuler"), defaut=1) != 0:
            return
        try:
            plan = plan_depuis_csv(self.cle, [], texte)
            noms, remarques = importer_plan_csv(plan, texte)
        except (ErreurDOE, OSError) as e:
            messagebox.showerror(TITRE, str(e))
            return
        remarques.insert(0, "\nLe plan précédent a été remplacé par celui du fichier.")
        self._finir_import(plan, noms, remarques, True, texte)

    def _finir_import(self, plan, noms, remarques, reconstruit, texte=""):
        from tkinter import messagebox
        if reconstruit:
            if self.cle == "taguchi":                 # difficulté de changement des facteurs, relue dans le fichier exporté
                dif = difficultes_du_texte(texte)
                for f in plan.facteurs:
                    f["difficulte"] = dif.get(f["nom"], 1)
            self.restaurer(plan)                      # aligne aussi le tableau « Facteurs » sur le fichier
            self.v_rep.set("")
            deduit = options_deduites(plan)
            o = self.opt
            if self.cle in ("criblage", "factoriel", "surface"):
                if "rep" in deduit:
                    o["rep"].set(str(deduit["rep"]))
                if "centres" in deduit and self.cle != "surface":
                    o["centres"].set(str(deduit["centres"]))
                if "blocs" in deduit and self.cle in ("criblage", "factoriel"):
                    o["blocs"].set(str(deduit["blocs"]))
                if "aleatoire" in deduit:
                    o["alea"].set(bool(deduit["aleatoire"]))
                if self.cle == "factoriel" and deduit.get("multi"):
                    o["type"].set(TYPE_3N)
                elif self.cle == "factoriel" and "complet" in deduit:
                    o["type"].set("Plan complet" if deduit["complet"] else "Plan fractionnaire")
                self._maj_fractions()
                self.maj_formulaires()
            if self.cle == "taguchi":
                nr = len([c for c in plan.cols if c not in SYSTEME and c not in plan.noms_facteurs])
                self.opt["nrep"].set(str(max(1, nr)))
                self.opt["tableau"].set("Automatique")
                # interactions : relues dans la ligne « # Interactions : … » du fichier exporté
                noms_f = plan.noms_facteurs
                idx = []
                for a, b in interactions_du_texte(texte):
                    if a in noms_f and b in noms_f and a != b:
                        t = tuple(sorted((noms_f.index(a), noms_f.index(b))))
                        if t not in idx:
                            idx.append(t)
                self.interactions = idx
                plan.meta["interactions"] = [{"facteurs": [a + 1, b + 1], "colonnes": []} for a, b in idx]
                self._maj_liste_inter()
                if idx:
                    remarques.insert(0, "Interactions retrouvées dans le fichier : " + " ; ".join(f"{noms_f[a]} × {noms_f[b]}" for a, b in idx) + ".\n")
                else:
                    remarques.insert(0, "Aucune interaction dans le fichier : pour en étudier, les ajouter dans « Interactions à étudier » (onglet Plan) ; "
                                        "l'analyse les prend en compte.\n")
            lib = []
            if self.cle == "taguchi":
                lib.append(f"{len(plan.facteurs)} facteur(s) à niveaux " + " / ".join(str(len(f["niveaux"])) for f in plan.facteurs) + f", {plan.n} essais")
            if deduit.get("rep") and self.cle != "taguchi":
                lib.append(f"{deduit['rep']} répétition(s)")
            if "centres" in deduit and self.cle not in ("surface", "taguchi"):
                lib.append(f"{deduit['centres']} point(s) central(aux)")
            if deduit.get("blocs", 1) > 1:
                lib.append(f"{deduit['blocs']} blocs")
            if self.cle == "factoriel" and deduit.get("multi"):
                lib.append("plan complet à 2 et 3 niveaux")
            elif self.cle == "factoriel" and "complet" in deduit:
                lib.append("plan complet" if deduit["complet"] else "plan fractionnaire (générateurs non retrouvés)")
            if lib:
                remarques.insert(0, "Nota : " + ",\n".join(lib) + ".")
            remarques.insert(0, "Plan (sans régénération) ;\nTableaux d'alias & Informations "
                                "d'origine non disponibles.\n")
        self.afficher_plan()
        self.maj_formulaires()
        self.app.statut(f"Plan importé : réponse(s) {', '.join(noms)}.")
        if remarques:
            messagebox.showinfo(TITRE, "Import terminé.\n\n" + "\n".join(remarques))

    def copier_plan(self, mode):
        from tkinter import messagebox
        p = self.plan
        if p is None:
            messagebox.showinfo(TITRE, "Aucun plan à copier.")
            return
        cols = p.ordre_colonnes()
        idx = self._ordre_lignes()
        rows = [[p.cols[c][i] for c in cols] for i in idx]
        racine = self.app.root
        if mode == "calc":
            racine.clipboard_clear()
            racine.clipboard_append(tableau_tsv(cols, rows) + "\n")
            racine.update()
            self.app.statut("Plan copié : Ctrl+V dans une feuille Calc.")
        else:
            corps = f"<h2>{html.escape(p.titre)}</h2>\n" + tableau_html(cols, rows, entetes=cols, libre=True)
            texte = table_texte(cols, rows, libre=True)
            forme = copier_presse_papiers(racine, texte, document_html(corps))
            self.app.statut("Plan copié avec un Tableau : Ctrl+V dans Writer." if forme == "html" else
                            "Plan copié en texte (pour un tableau dans Writer : sudo apt install xclip).")

    def exporter(self):
        from tkinter import messagebox
        if self.plan is None:
            messagebox.showinfo(TITRE, "Aucun plan à exporter.")
            return
        chemin = choisir_fichier_ecriture(self.app.root, title="Exporter le plan", defaultextension=".csv", filetypes=[("CSV", "*.csv")],
                                          initialdir=str(Path.home()), initialfile=f"plan_{self.cle}.csv")
        if chemin:
            self.plan.exporter_csv(chemin)
            self.app.statut(f"Plan exporté : {Path(chemin).name}")

    # ------------------------------------------------------------------ page 2 : analyse
    def _page_analyse(self, nb):
        tk, ttk = self.app.tk, self.app.ttk
        f = ttk.Frame(nb)
        nb.add(f, text="2. Analyse")
        cad = ttk.LabelFrame(f, text="Paramètres de l'analyse")
        cad.pack(fill="x", padx=6, pady=6)
        if self.cle == "taguchi":
            ttk.Label(cad, text="Réponses utilisées\n(sélection multiple)").grid(row=0, column=0, padx=6, pady=4, sticky="ne")
            cadre_rep = ttk.Frame(cad)
            cadre_rep.grid(row=0, column=1, rowspan=3, padx=4, pady=4, sticky="w")
            self.lb_rep = tk.Listbox(cadre_rep, selectmode="multiple", height=4, width=22, exportselection=False)
            asc_rep = ttk.Scrollbar(cadre_rep, orient="vertical", command=self.lb_rep.yview)
            self.lb_rep.configure(yscrollcommand=asc_rep.set)
            basculer_selection(self.lb_rep)
            self.lb_rep.pack(side="left", fill="y")
            asc_rep.pack(side="left", fill="y")
            ttk.Label(cad, text="Type de rapport signal/bruit").grid(row=0, column=2, padx=(14, 4), sticky="e")
            ttk.Combobox(cad, textvariable=self.v_rsb, state="readonly", width=38, values=[l for l, _ in TYPES_RSB]).grid(row=0, column=3, sticky="w")
            ttk.Checkbutton(cad, text="Regrouper automatiquement les termes non significatifs (erreur)", variable=self.v_regroup).grid(row=1, column=2, columnspan=2, sticky="w", padx=(14, 4))
            ttk.Label(cad, text="Essais de confirmation").grid(row=2, column=2, padx=(14, 4), sticky="e")
            ttk.Entry(cad, textvariable=self.v_nconf, width=6).grid(row=2, column=3, sticky="w")
        else:
            ttk.Label(cad, text="Réponse").grid(row=0, column=0, padx=6, pady=4, sticky="e")
            self.cb_rep_a = ttk.Combobox(cad, textvariable=self.v_rep, state="readonly", width=18)
            self.cb_rep_a.grid(row=0, column=1, sticky="w")
            ttk.Label(cad, text="Modèle").grid(row=0, column=2, padx=(14, 4), sticky="e")
            self.cb_modele = ttk.Combobox(cad, textvariable=self.v_modele, state="readonly", width=52, values=[l for l, _ in MODELES[self.cle]])
            self.cb_modele.grid(row=0, column=3, sticky="w")
            ttk.Checkbutton(cad, text="Réduire le modèle (élimination pas à pas des termes dont la p-value dépasse le risque α)",
                            variable=self.v_reduire).grid(row=1, column=0, columnspan=4, sticky="w", padx=6)
            ttk.Label(cad, text="Covariable(s)\n(facultatif)").grid(row=0, column=4, padx=(14, 4), pady=4, sticky="ne")
            # sélection « multiple » : un clic sélectionne, un second clic désélectionne ; ascenseur si la liste est longue
            cadre_cov = ttk.Frame(cad)
            cadre_cov.grid(row=0, column=5, rowspan=3, padx=4, pady=4, sticky="w")
            self.lb_cov = tk.Listbox(cadre_cov, selectmode="multiple", height=3, width=20, exportselection=False)
            asc_cov = ttk.Scrollbar(cadre_cov, orient="vertical", command=self.lb_cov.yview)
            self.lb_cov.configure(yscrollcommand=asc_cov.set)
            basculer_selection(self.lb_cov)
            self.lb_cov.pack(side="left", fill="y")
            asc_cov.pack(side="left", fill="y")
            if self.cle == "melange":
                ttk.Checkbutton(cad, text="Utiliser les pseudo-composants (bornes inférieures retranchées)", variable=self.v_pseudo).grid(row=2, column=0, columnspan=4, sticky="w", padx=6)
        ttk.Button(cad, text="Analyser", command=self.analyser).grid(row=3, column=0, padx=6, pady=6, sticky="w")
        self._zone(f, "analyse")

    def _params_modele(self):
        r = self.v_rep.get()
        if self.plan is None:
            raise ErreurDOE("Générer d'abord un plan.")
        if r not in self.plan.reponses:
            raise ErreurDOE("Choisir une réponse.")
        if self.plan.nb_renseignes(r) < 2:
            raise ErreurDOE(f"La réponse « {r} » doit être renseignée pour au moins 2 essais.")
        p = {"reponse": r, "modele": code_de(self.v_modele.get(), self._modeles()), "reduire": bool(self.v_reduire.get()),
             "alpha_sortie": self.app._alpha()}
        if self.cle == "melange":
            p["pseudo"] = bool(self.v_pseudo.get())
        cov = [c for c in self._covariables() if c != r]
        if cov:
            p["covariables"] = cov
        return p

    def _covariables(self):
        """Colonnes numériques du plan (hors facteurs) retenues comme covariables dans la liste de l'onglet Analyse."""
        lb = getattr(self, "lb_cov", None)
        if lb is None:
            return []
        return [lb.get(i) for i in lb.curselection()]

    def _params_taguchi(self):
        if self.plan is None:
            raise ErreurDOE("Générer d'abord un plan.")
        reps = [self.lb_rep.get(i) for i in self.lb_rep.curselection()]
        if not reps:
            raise ErreurDOE("Sélectionner au moins une réponse.")
        for r in reps:
            if self.plan.nb_renseignes(r) < self.plan.n:
                raise ErreurDOE(f"La réponse « {r} » n'est pas renseignée pour tous les essais.")
        nc = lire_nombre(self.v_nconf.get(), "le nombre d'essais de confirmation")
        if nc is None or nc < 1:
            raise ErreurDOE("Le nombre d'essais de confirmation doit être au moins 1.")
        return {"reponses": reps, "type_rsb": code_de(self.v_rsb.get(), TYPES_RSB), "regroupement": "auto" if self.v_regroup.get() else "aucun",
                "n_confirmation": nc}

    def analyser(self):
        from tkinter import messagebox
        try:
            p = self._params_taguchi() if self.cle == "taguchi" else self._params_modele()
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.app.lancer(self.zones["analyse"], "analyse", p)

    # ------------------------------------------------------------------ page 3 : surfaces
    def _page_surfaces(self, nb):
        tk, ttk = self.app.tk, self.app.ttk
        f = ttk.Frame(nb)
        nb.add(f, text="3. Graphiques du modèle")
        cad = ttk.LabelFrame(f, text="Représentation du modèle ajusté (utilise le modèle choisi dans l'onglet Analyse)")
        cad.pack(fill="x", padx=6, pady=6)
        ttk.Label(cad, text="Réponse").grid(row=0, column=0, padx=6, pady=4, sticky="e")
        self.cb_rep_s = ttk.Combobox(cad, textvariable=self.v_rep, state="readonly", width=18)
        self.cb_rep_s.grid(row=0, column=1, sticky="w")
        self.frm_axes = ttk.Frame(cad)
        self.frm_axes.grid(row=1, column=0, columnspan=6, sticky="ew", padx=6, pady=4)
        ttk.Button(cad, text="Tracer", command=self.tracer).grid(row=2, column=0, padx=6, pady=6, sticky="w")
        self._zone(f, "surfaces")

    def _maj_axes(self):
        if self.cle not in ("factoriel", "surface", "melange"):
            return
        ttk = self.app.ttk
        for w in self.frm_axes.winfo_children():
            w.destroy()
        p = self.plan
        if p is None:
            return
        noms = p.noms_facteurs
        self.fixes_vars = {}
        if self.cle == "melange":
            ttk.Label(self.frm_axes, text="Composants du triangle").grid(row=0, column=0, sticky="e", padx=4)
            for j, v in enumerate((self.v_ca, self.v_cb, self.v_cc)):
                if v.get() not in noms:
                    v.set(noms[j] if j < len(noms) else "")
                ttk.Combobox(self.frm_axes, textvariable=v, state="readonly", width=14, values=noms).grid(row=0, column=1 + j, padx=3)
            if len(noms) > 3:
                ttk.Label(self.frm_axes, text="Proportions de référence des autres composants (facultatif) :").grid(row=1, column=0, columnspan=4, sticky="w", pady=(6, 2))
                for j, n in enumerate(noms):
                    self.fixes_vars[n] = self.app.tk.StringVar()
                    ttk.Label(self.frm_axes, text=n).grid(row=2 + j // 4 * 2, column=j % 4, sticky="w", padx=4)
                    ttk.Entry(self.frm_axes, textvariable=self.fixes_vars[n], width=10).grid(row=3 + j // 4 * 2, column=j % 4, sticky="w", padx=4)
            return
        quant = [f["nom"] for f in p.facteurs if f.get("type", "num") == "num"]
        if self.v_ax.get() not in quant:
            self.v_ax.set(quant[0] if quant else "")
        if self.v_ay.get() not in quant or self.v_ay.get() == self.v_ax.get():
            self.v_ay.set(quant[1] if len(quant) > 1 else "")
        ttk.Label(self.frm_axes, text="Axe horizontal").grid(row=0, column=0, sticky="e", padx=4)
        ttk.Combobox(self.frm_axes, textvariable=self.v_ax, state="readonly", width=14, values=quant).grid(row=0, column=1, padx=3)
        ttk.Label(self.frm_axes, text="Axe vertical").grid(row=0, column=2, sticky="e", padx=4)
        ttk.Combobox(self.frm_axes, textvariable=self.v_ay, state="readonly", width=14, values=quant).grid(row=0, column=3, padx=3)
        ttk.Label(self.frm_axes, text="Type").grid(row=0, column=4, sticky="e", padx=4)
        ttk.Combobox(self.frm_axes, textvariable=self.v_graphe, state="readonly", width=18, values=[l for l, _ in TYPES_GRAPHE]).grid(row=0, column=5, padx=3)
        if len(noms) > 2:
            ttk.Label(self.frm_axes, text="Valeurs des autres facteurs (vide = centre du domaine ; facteur qualitatif : niveau à fixer) :").grid(row=1, column=0, columnspan=6, sticky="w", pady=(6, 2))
            for j, f in enumerate(p.facteurs):
                n = f["nom"]
                self.fixes_vars[n] = self.app.tk.StringVar()
                ttk.Label(self.frm_axes, text=n).grid(row=2 + j // 4 * 2, column=j % 4 * 1 if False else j % 4, sticky="w", padx=4)
                if f.get("type") == "cat":
                    self.fixes_vars[n].set(str(f["niveaux"][0]))
                    w = ttk.Combobox(self.frm_axes, textvariable=self.fixes_vars[n], state="readonly", width=12, values=[str(x) for x in f["niveaux"]])
                else:
                    w = ttk.Entry(self.frm_axes, textvariable=self.fixes_vars[n], width=12)
                w.grid(row=3 + j // 4 * 2, column=j % 4, sticky="w", padx=4)

    def tracer(self):
        from tkinter import messagebox
        try:
            p = self._params_modele()
            fixes = {}
            for n, v in self.fixes_vars.items():
                t = v.get().strip()
                f = next(f for f in self.plan.facteurs if f["nom"] == n)
                if not t and f.get("type") == "cat" and f.get("niveaux"):
                    t = str(f["niveaux"][0])            # un facteur qualitatif n'a pas de « centre » : premier niveau par défaut
                if not t:
                    continue
                fixes[n] = t if f.get("type") == "cat" else lire_nombre(t, f"la valeur de « {n} »")
            p["fixes"] = fixes
            if self.cle == "melange":
                if len(self.plan.facteurs) < 3:
                    raise ErreurDOE("Le diagramme ternaire exige au moins trois composants.")
                noms = self.plan.noms_facteurs
                ch = [self.v_ca.get(), self.v_cb.get(), self.v_cc.get()]
                if len(set(ch)) < 3 or any(c not in noms for c in ch):
                    raise ErreurDOE("Choisir trois composants différents pour le triangle.")
                p["composants_axes"] = [noms.index(c) + 1 for c in ch]
            else:
                if not self.v_ax.get() or not self.v_ay.get() or self.v_ax.get() == self.v_ay.get():
                    if sum(1 for f in self.plan.facteurs if f.get("type", "num") == "num") < 2:
                        raise ErreurDOE("Ce graphique exige au moins deux facteurs quantitatifs pour les axes : les facteurs qualitatifs "
                                        "ne peuvent pas être représentés sur un axe (ils se fixent à un niveau).")
                    raise ErreurDOE("Choisir 2 facteurs quantitatifs différents pour les axes.")
                p.update({"axe_x": self.v_ax.get(), "axe_y": self.v_ay.get(), "type": code_de(self.v_graphe.get(), TYPES_GRAPHE)})
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.app.lancer(self.zones["surfaces"], "surfaces", p)

    # ------------------------------------------------------------------ page 4 : prévision et optimisation
    def _page_prevision(self, nb):
        tk, ttk = self.app.tk, self.app.ttk
        f = ttk.Frame(nb)
        nb.add(f, text="4. Prévision" if self.cle == "taguchi" else "4. Prévision et optimisation")
        if self.cle == "taguchi":
            self._bloc_prevision(f)
            return
        sous = ttk.Notebook(f)
        sous.pack(fill="both", expand=True, padx=2, pady=2)
        a, b = ttk.Frame(sous), ttk.Frame(sous)
        sous.add(a, text="Prévision")
        sous.add(b, text="Optimisation")
        self._bloc_prevision(a)
        self._bloc_optimisation(b)

    def _bloc_prevision(self, f):
        tk, ttk = self.app.tk, self.app.ttk
        cad = ttk.LabelFrame(f, text="Points à prévoir")
        cad.pack(fill="x", padx=6, pady=6)
        if self.cle != "taguchi":
            ttk.Label(cad, text="Réponse").grid(row=0, column=0, padx=6, pady=4, sticky="e")
            self.cb_rep_p = ttk.Combobox(cad, textvariable=self.v_rep, state="readonly", width=18)
            self.cb_rep_p.grid(row=0, column=1, sticky="w")
        self.frm_prev = ttk.Frame(cad)
        self.frm_prev.grid(row=1, column=0, columnspan=6, sticky="ew", padx=6, pady=2)
        barre = ttk.Frame(cad)
        barre.grid(row=2, column=0, columnspan=6, sticky="w", padx=6, pady=4)
        ttk.Button(barre, text="Ajouter le point", command=self.ajouter_point).pack(side="left")
        ttk.Button(barre, text="Retirer", command=self.retirer_point).pack(side="left", padx=4)
        ttk.Button(barre, text="Valeurs centrales" if self.cle != "taguchi" else "Premiers niveaux", command=self.valeurs_centrales).pack(side="left", padx=4)
        ttk.Button(barre, text="Utiliser l'optimum", command=self.utiliser_optimum).pack(side="left", padx=4)
        ttk.Button(barre, text="Prévoir", command=self.prevoir).pack(side="left", padx=12)
        self.liste_pts = tk.Listbox(cad, height=4, exportselection=False)
        self.liste_pts.grid(row=3, column=0, columnspan=6, sticky="ew", padx=6, pady=(0, 6))
        cad.columnconfigure(5, weight=1)
        self.points = []
        self._zone(f, "prevision")

    def _bloc_optimisation(self, f):
        tk, ttk = self.app.tk, self.app.ttk
        cad = ttk.LabelFrame(f, text="Objectifs (fonction de désirabilité de Derringer et Suich)")
        cad.pack(fill="x", padx=6, pady=6)
        self.frm_opt = ttk.Frame(cad)
        self.frm_opt.pack(fill="x", padx=6, pady=4)
        ttk.Label(cad, text="Valeurs de la cible et des limites : vide = déduit des valeurs observées.", foreground="#666666").pack(anchor="w", padx=6)
        ttk.Button(cad, text="Optimiser", command=self.optimiser).pack(anchor="w", padx=6, pady=6)
        self._zone(f, "optimisation")

    def _valeur_defaut(self, f):
        if self.cle == "taguchi":
            return str(f["niveaux"][0])
        if f.get("type") == "cat":
            return str(f["niveaux"][0])
        if "bas" in f and "haut" in f:
            if self.cle == "melange":
                col = [v for v in self.plan.cols[f["nom"]] if v is not None]
                return fmt_nombre(sum(col) / len(col), 6) if col else ""
            return fmt_nombre((f["bas"] + f["haut"]) / 2, 6)
        return ""

    def _maj_prevision(self):
        ttk = self.app.ttk
        for w in self.frm_prev.winfo_children():
            w.destroy()
        self.prev_vars = {}
        self.points = []
        self.liste_pts.delete(0, "end")
        p = self.plan
        if p is None:
            return
        for j, f in enumerate(p.facteurs):
            n = f["nom"]
            v = self.app.tk.StringVar(value=self._valeur_defaut(f))
            self.prev_vars[n] = v
            ttk.Label(self.frm_prev, text=n).grid(row=j // 4 * 2, column=j % 4, sticky="w", padx=4)
            if self.cle == "taguchi" or f.get("type") == "cat":
                w = ttk.Combobox(self.frm_prev, textvariable=v, state="readonly", width=12, values=[str(x) for x in f["niveaux"]])
            else:
                w = ttk.Entry(self.frm_prev, textvariable=v, width=12)
            w.grid(row=j // 4 * 2 + 1, column=j % 4, sticky="w", padx=4, pady=(0, 4))

    def valeurs_centrales(self):
        if self.plan is None:
            return
        for f in self.plan.facteurs:
            self.prev_vars[f["nom"]].set(self._valeur_defaut(f))

    def _lire_point(self):
        pt = {}
        for f in self.plan.facteurs:
            n = f["nom"]
            t = self.prev_vars[n].get().strip()
            if not t:
                raise ErreurDOE(f"Saisir une valeur pour « {n} ».")
            if self.cle == "taguchi" or f.get("type") == "cat":
                pt[n] = t
            else:
                pt[n] = lire_nombre(t, f"la valeur de « {n} »")
        return pt

    def ajouter_point(self):
        from tkinter import messagebox
        if self.plan is None:
            messagebox.showinfo(TITRE, "Générer d'abord un plan.")
            return
        try:
            pt = self._lire_point()
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.points.append(pt)
        self.liste_pts.insert("end", " ; ".join(f"{k} = {fmt_nombre(v, 6)}" for k, v in pt.items()))

    def retirer_point(self):
        sel = self.liste_pts.curselection()
        if sel:
            del self.points[sel[0]]
            self.liste_pts.delete(sel[0])

    def utiliser_optimum(self):
        from tkinter import messagebox
        o = self.dernier_optimum
        if not o:
            messagebox.showinfo(TITRE, "Aucun optimum disponible : lancer d'abord " + ("l'analyse." if self.cle == "taguchi" else "l'optimisation."))
            return
        for n, v in o.items():
            if n in self.prev_vars:
                self.prev_vars[n].set(fmt_nombre(v, 8) if not isinstance(v, str) else v)

    def prevoir(self):
        from tkinter import messagebox
        try:
            if self.plan is None:
                raise ErreurDOE("Générer d'abord un plan.")
            pts = list(self.points) or [self._lire_point()]
            p = self._params_taguchi() if self.cle == "taguchi" else self._params_modele()
            p["points"] = pts
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.app.lancer(self.zones["prevision"], "prevision", p)

    def _maj_optim(self):
        if self.cle == "taguchi":
            return
        tk, ttk = self.app.tk, self.app.ttk
        for w in self.frm_opt.winfo_children():
            w.destroy()
        old = self.optim_lignes
        self.optim_lignes = {}
        if self.plan is None:
            return
        for j, t in enumerate(["Utiliser", "Réponse", "But", "Limite inférieure", "Cible", "Limite supérieure", "Importance"]):
            ttk.Label(self.frm_opt, text=t, font=("TkDefaultFont", 9, "bold")).grid(row=0, column=j, padx=4, sticky="w")
        for i, r in enumerate(self.plan.reponses):
            o = old.get(r) or {"use": tk.BooleanVar(value=True), "but": tk.StringVar(value=BUTS[0][0]), "inf": tk.StringVar(), "cible": tk.StringVar(),
                               "sup": tk.StringVar(), "imp": tk.StringVar(value="1")}
            self.optim_lignes[r] = o
            ttk.Checkbutton(self.frm_opt, variable=o["use"]).grid(row=i + 1, column=0)
            ttk.Label(self.frm_opt, text=r).grid(row=i + 1, column=1, sticky="w", padx=4)
            ttk.Combobox(self.frm_opt, textvariable=o["but"], state="readonly", width=18, values=[l for l, _ in BUTS]).grid(row=i + 1, column=2, padx=4, pady=1)
            for c, k in ((3, "inf"), (4, "cible"), (5, "sup"), (6, "imp")):
                ttk.Entry(self.frm_opt, textvariable=o[k], width=11).grid(row=i + 1, column=c, padx=4)

    def optimiser(self):
        from tkinter import messagebox
        try:
            if self.plan is None:
                raise ErreurDOE("Générer d'abord un plan.")
            base = self._params_modele_sans_reponse()
            reps = []
            for r, o in self.optim_lignes.items():
                if not o["use"].get():
                    continue
                if self.plan.nb_renseignes(r) < 2:
                    raise ErreurDOE(f"La réponse « {r} » doit être renseignée pour au moins 2 essais.")
                d = {"nom": r, "but": code_de(o["but"].get(), BUTS)}
                for k in ("inf", "cible", "sup"):
                    v = lire_nombre(o[k].get(), f"{k} de « {r} »")
                    if v is not None:
                        d[k] = v
                imp = lire_nombre(o["imp"].get() or "1", f"l'importance de « {r} »")
                if imp is None or imp <= 0:
                    raise ErreurDOE(f"L'importance de « {r} » doit être strictement positive.")
                d["importance"] = imp
                reps.append(d)
            if not reps:
                raise ErreurDOE("Cocher au moins une réponse à optimiser.")
            base["reponses"] = reps
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.app.lancer(self.zones["optimisation"], "optimisation", base)

    def _params_modele_sans_reponse(self):
        p = {"modele": code_de(self.v_modele.get(), self._modeles()), "reduire": bool(self.v_reduire.get()), "alpha_sortie": self.app._alpha()}
        if self.cle == "melange":
            p["pseudo"] = bool(self.v_pseudo.get())
        cov = self._covariables()
        if cov:
            p["covariables"] = cov
        return p

    # ------------------------------------------------------------------ synchronisation des formulaires
    def _modeles(self):
        """Liste des modèles proposés : plans à 3 niveaux (termes quadratiques) ou liste de la famille."""
        if self.cle == "factoriel" and self.plan is not None and (self.plan.meta or {}).get("niveaux") == 3:
            return MODELES_3N
        return MODELES[self.cle]

    def _maj_modeles(self):
        if self.cle not in ("criblage", "factoriel", "surface", "melange"):
            return
        liste = self._modeles()
        cb = getattr(self, "cb_modele", None)
        if cb is not None:
            cb.configure(values=[l for l, _ in liste])
        if self.v_modele.get() not in [l for l, _ in liste]:
            self.v_modele.set(libelle_de("quadratique" if liste is MODELES_3N else MODELE_DEFAUT.get(self.cle), liste))

    def maj_formulaires(self):
        self._maj_modeles()
        p = self.plan
        reps = list(p.reponses) if p else []
        for nom in ("cb_rep_a", "cb_rep_s", "cb_rep_p"):
            w = getattr(self, nom, None)
            if w is not None:
                w.configure(values=reps)
        if self.cle == "taguchi":
            sel = [self.lb_rep.get(i) for i in self.lb_rep.curselection()]
            self.lb_rep.delete(0, "end")
            for r in reps:
                self.lb_rep.insert("end", r)
            for i, r in enumerate(reps):
                if r in sel or not sel:
                    self.lb_rep.selection_set(i)
        elif self.v_rep.get() not in reps:
            self.v_rep.set(reps[0] if reps else "")
        lb = getattr(self, "lb_cov", None)
        if lb is not None:
            sel = [lb.get(i) for i in lb.curselection()]
            lb.delete(0, "end")
            for r in reps:
                lb.insert("end", r)
            for i, r in enumerate(reps):
                if r in sel:
                    lb.selection_set(i)
        self._maj_axes()
        self._maj_prevision()
        self._maj_optim()
        for z in self.zones.values():
            z.reinitialiser()
        pmc = getattr(self.app, "page_mc", None)
        if pmc is not None:
            pmc.rafraichir()

    # ------------------------------------------------------------------ projet
    def etat_pour_projet(self):
        return self.plan

    def restaurer(self, plan):
        self.plan = plan
        if plan is not None:
            self.v_nb.set(str(len(plan.facteurs)))
            self._maj_nb()
            for v, f in zip(self.lignes_fact, plan.facteurs):
                v["nom"].set(f["nom"])
                if self.cle == "taguchi":
                    v["niv"].set(" ; ".join(str(x) for x in f["niveaux"]))
                    v["dif"].set(next((l for l, c in DIFFICULTES if c == f.get("difficulte", 1)), DIFFICULTES[0][0]))
                elif self.cle == "melange":
                    v["a"].set(fmt_nombre(f["bas"], 8))
                    v["b"].set(fmt_nombre(f["haut"], 8))
                elif f.get("type") == "cat":
                    v["a"].set(str(f["niveaux"][0]))
                    v["b"].set(str(f["niveaux"][1]))
                else:
                    v["a"].set(fmt_nombre(f["bas"], 8))
                    v["b"].set(fmt_nombre(f["haut"], 8))
                    if self.cle == "factoriel":
                        v["n3"].set(f.get("nb_niveaux") == 3)
            if self.cle == "factoriel" and (plan.meta or {}).get("niveaux") == 3:
                self.opt["type"].set(TYPE_3N)
                self._etat_options()
            if self.cle == "taguchi":
                paires = []
                for it in (plan.meta or {}).get("interactions") or []:
                    f = it.get("facteurs") if isinstance(it, dict) else None
                    if f and len(f) == 2 and 1 <= int(f[0]) <= len(plan.facteurs) and 1 <= int(f[1]) <= len(plan.facteurs):
                        paires.append(tuple(sorted((int(f[0]) - 1, int(f[1]) - 1))))
                self.interactions = list(dict.fromkeys(paires))
        self._maj_liste_inter()
        self.dernier_optimum = None
        self.afficher_plan()
        self.maj_formulaires()


# =============================================================================
#  Onglet Monte-Carlo : propagation de la variabilité des facteurs vers la réponse
# =============================================================================
LOIS_MC = [("Normale", "normale"), ("Uniforme", "uniforme"), ("Triangulaire", "triangulaire"), ("Normale tronquée au domaine", "tronquee"), ("Fixe", "fixe")]
OBJECTIFS_ROBUSTE = [("Maximiser le Cpk (limites de spécification)", "cpk"), ("Minimiser la perte quadratique (écart à la cible)", "perte"),
                     ("Minimiser l'écart-type de la réponse", "ecart")]


class PageMonteCarlo:
    def __init__(self, app, parent):
        tk, ttk = app.tk, app.ttk
        self.app = app
        self.dernier_optimum = None
        self.cles = list(FAMILLES)
        self.titres = {FAMILLES[c]["titre"]: c for c in self.cles}
        self.lignes, self.memo = {}, {}
        self.cle_cour = ONGLET_DEFAUT if ONGLET_DEFAUT in self.cles else self.cles[0]
        self.v_src = tk.StringVar(value=FAMILLES[self.cle_cour]["titre"])
        self.v_rep = tk.StringVar()
        self.v_txt = tk.StringVar()
        self.v_lsl, self.v_usl, self.v_cible = tk.StringVar(), tk.StringVar(), tk.StringVar()
        self.v_cpk = tk.StringVar(value="1,33")
        self.v_n, self.v_graine = tk.StringVar(value="10000"), tk.StringVar(value="12345")
        self.v_bruit = tk.BooleanVar(value=True)
        self.v_obj = tk.StringVar(value=OBJECTIFS_ROBUSTE[0][0])
        barre = ttk.Frame(parent)                      # boutons d'action : hors du volet défilant, donc toujours visibles
        barre.pack(fill="x", padx=8, pady=(6, 2))
        pan = ttk.PanedWindow(parent, orient="vertical")
        pan.pack(fill="both", expand=True, padx=2, pady=2)
        haut = CadreDefilant(pan)
        pan.add(haut.frame, weight=2)
        # le volet des spécifications et options est affiché presque en entier, dès que l'onglet est affiché pour la première fois
        etat_volet = {"fait": False}

        def _placer_une_fois(_e=None):
            if not etat_volet["fait"]:
                etat_volet["fait"] = True
                pan.after(120, lambda: placer_volet(pan, 0.66))
        pan.bind("<Map>", _placer_une_fois, add="+")
        corps = haut.interieur
        cad = ttk.LabelFrame(corps, text="Modèle utilisé (c.f. l'onglet Analyse du plan choisi)")
        cad.pack(fill="x", padx=6, pady=(6, 3))
        ttk.Label(cad, text="Plan").grid(row=0, column=0, padx=6, pady=4, sticky="e")
        cb = ttk.Combobox(cad, textvariable=self.v_src, state="readonly", width=16, values=list(self.titres))
        cb.grid(row=0, column=1, sticky="w")
        cb.bind("<<ComboboxSelected>>", lambda e: self.rafraichir())
        ttk.Label(cad, text="Réponse").grid(row=0, column=2, padx=(14, 4), sticky="e")
        self.cb_rep = ttk.Combobox(cad, textvariable=self.v_rep, state="readonly", width=18)
        self.cb_rep.grid(row=0, column=3, sticky="w")
        self.cb_rep.bind("<<ComboboxSelected>>", lambda e: self.rafraichir())
        lbl_txt = ttk.Label(cad, textvariable=self.v_txt, foreground="#555555", wraplength=1000, justify="left")
        lbl_txt.grid(row=1, column=0, columnspan=6, sticky="w", padx=6, pady=(0, 4))
        suivre_largeur(lbl_txt, cad)
        self.cad_fact = ttk.LabelFrame(corps, text="Variabilité des facteurs (valeurs réelles : moyenne et écart-type de chaque loi)")
        self.cad_fact.pack(fill="x", padx=6, pady=3)
        self.frm_fact = ttk.Frame(self.cad_fact)
        self.frm_fact.pack(fill="x", padx=6, pady=4)
        self.v_note = tk.StringVar()
        lbl_note = ttk.Label(self.cad_fact, foreground="#666666", wraplength=1000, justify="left", textvariable=self.v_note)
        lbl_note.pack(anchor="w", padx=6, pady=(0, 4))
        suivre_largeur(lbl_note, self.cad_fact)
        cad2 = ttk.LabelFrame(corps, text="Spécifications et options")
        cad2.pack(fill="x", padx=6, pady=3)
        for c, (t, v, w) in enumerate((("Limite inférieure", self.v_lsl, 9), ("Limite supérieure", self.v_usl, 9), ("Cible", self.v_cible, 9), ("Cpk visé (tolérance)", self.v_cpk, 7))):
            ttk.Label(cad2, text=t).grid(row=0, column=2 * c, padx=(10, 4), pady=4, sticky="e")
            ttk.Entry(cad2, textvariable=v, width=w).grid(row=0, column=2 * c + 1, sticky="w")
        ttk.Label(cad2, text="Nombre de tirages").grid(row=1, column=0, padx=(10, 4), pady=4, sticky="e")
        ttk.Entry(cad2, textvariable=self.v_n, width=9).grid(row=1, column=1, sticky="w")
        ttk.Label(cad2, text="Graine").grid(row=1, column=2, padx=(10, 4), sticky="e")
        ttk.Entry(cad2, textvariable=self.v_graine, width=9).grid(row=1, column=3, sticky="w")
        ttk.Checkbutton(cad2, text="Ajouter le bruit résiduel du modèle (écart-type résiduel S)", variable=self.v_bruit).grid(row=1, column=4, columnspan=4, sticky="w", padx=10)
        ttk.Label(cad2, text="Objectif de l'optimisation robuste").grid(row=2, column=0, columnspan=2, padx=(10, 4), pady=4, sticky="e")
        ttk.Combobox(cad2, textvariable=self.v_obj, state="readonly", width=48, values=[l for l, _ in OBJECTIFS_ROBUSTE]).grid(row=2, column=2, columnspan=5, sticky="w")
        ttk.Button(barre, text="Simuler", command=lambda: self.lancer("montecarlo")).pack(side="left")
        self.btn_rob = ttk.Button(barre, text="Optimisation robuste", command=lambda: self.lancer("robuste"))
        self.btn_rob.pack(side="left", padx=6)
        self.btn_tol = ttk.Button(barre, text="Tolérance inverse", command=lambda: self.lancer("tolerance"))
        self.btn_tol.pack(side="left")
        self.btn_app = ttk.Button(barre, text="Reprendre le réglage robuste comme moyennes", command=self.appliquer_robuste)
        self.btn_app.pack(side="left", padx=14)
        self.zone = ZoneResultat(pan, app, app.familles[self.cle_cour], "montecarlo")
        pan.add(self.zone.frame, weight=3)
        app.zones.append(self.zone)
        self.rafraichir()

    # ------------------------------------------------------------------ formulaire
    def _fam(self):
        return self.app.familles[self.titres.get(self.v_src.get(), self.cle_cour)]

    def _memoriser(self):
        for nom, l in self.lignes.items():
            self.memo[(self.cle_cour, nom)] = {k: v.get() for k, v in l["v"].items()}

    def rafraichir(self):
        tk, ttk = self.app.tk, self.app.ttk
        self._memoriser()
        fam = self._fam()
        self.cle_cour = fam.cle
        for w in self.frm_fact.winfo_children():
            w.destroy()
        self.lignes = {}
        taguchi = fam.cle == "taguchi"
        self.cad_fact.configure(text="Proportion de chaque niveau des facteurs" if taguchi else "Variabilité des facteurs (valeurs réelles : moyenne et écart-type de chaque loi)")
        self.v_note.set("Saisir la proportion d'utilisation de chaque niveau, en % (le total est ramené à 100 %). Tous les niveaux à parts égales par défaut." if taguchi else
                        "La case « Ajustable » désigne les facteurs dont la moyenne peut être modifiée par l'optimisation robuste. Pour un facteur qualitatif, saisir la proportion "
                        "du premier niveau (en %). Pour un mélange, les composants tirés sont ramenés à une somme égale à 1.")
        p = fam.plan
        if p is None:
            self.cb_rep.configure(values=[])
            self.v_rep.set("")
            self.v_txt.set("Aucun plan dans l'onglet « %s » : générer un plan et saisir ses réponses." % FAMILLES[fam.cle]["titre"])
            for b in (self.btn_rob, self.btn_tol, self.btn_app):
                b.configure(state="disabled" if fam.cle == "taguchi" else "normal")
            return
        taguchi = fam.cle == "taguchi"
        for b in (self.btn_rob, self.btn_tol, self.btn_app):
            b.configure(state="disabled" if taguchi else "normal")
        if taguchi:
            self._rafraichir_taguchi(fam)
            return
        reps = list(p.reponses)
        self.cb_rep.configure(values=reps)
        self.cb_rep.configure(state="readonly")
        if self.v_rep.get() not in reps:
            self.v_rep.set(fam.v_rep.get() if fam.v_rep.get() in reps else (reps[0] if reps else ""))
        rep = self.v_rep.get()
        covs = [c for c in fam._covariables() if c != rep]
        modele = fam.v_modele.get()
        self.v_txt.set("Modèle : %s%s%s. Les réglages (modèle, réduction, covariables) se modifient dans l'onglet Analyse du plan." %
                       (modele or "—", " ; modèle réduit" if fam.v_reduire.get() else "", (" ; covariable(s) : " + ", ".join(covs)) if covs else ""))
        for j, t in enumerate(["Facteur", "Loi", "Moyenne", "Écart-type", "Ajustable", ""]):
            ttk.Label(self.frm_fact, text=t, font=("TkDefaultFont", 9, "bold")).grid(row=0, column=j, padx=4, sticky="w")
        ligne = 1
        for f in p.facteurs:
            nom = f["nom"]
            cat = f.get("type") == "cat"
            if "bas" in f and "haut" in f and not cat:
                if fam.cle == "melange":
                    col = [x for x in p.cols[nom] if x is not None]
                    m0 = sum(col) / len(col) if col else (f["bas"] + f["haut"]) / 2
                else:
                    m0 = (f["bas"] + f["haut"]) / 2
                defaut = {"loi": LOIS_MC[0][0], "m": fmt_nombre(m0, 6), "s": fmt_nombre((f["haut"] - f["bas"]) / 12, 4), "aj": True}
                info = "domaine : %s à %s" % (fmt_nombre(f["bas"], 6), fmt_nombre(f["haut"], 6))
            elif cat:
                defaut = {"loi": "Qualitatif", "m": "50", "s": "", "aj": True}
                info = "%% de « %s » (le reste : « %s »)" % (f["niveaux"][0], f["niveaux"][1])
            else:
                continue
            self._ligne(ligne, nom, defaut, info, cat, True)
            ligne += 1
        for c in covs:
            col = [x for x in p.cols[c] if x is not None]
            if not col:
                continue
            m = sum(col) / len(col)
            s = (sum((x - m) ** 2 for x in col) / (len(col) - 1)) ** 0.5 if len(col) > 1 else 0.0
            self._ligne(ligne, c, {"loi": LOIS_MC[0][0], "m": fmt_nombre(m, 6), "s": fmt_nombre(s, 4), "aj": False}, "covariable", False, False)
            ligne += 1

    def _ligne(self, r, nom, defaut, info, cat, ajustable):
        tk, ttk = self.app.tk, self.app.ttk
        mem = self.memo.get((self.cle_cour, nom)) or {}
        v = {"loi": tk.StringVar(value=mem.get("loi", defaut["loi"])), "m": tk.StringVar(value=mem.get("m", defaut["m"])),
             "s": tk.StringVar(value=mem.get("s", defaut["s"])), "aj": tk.BooleanVar(value=mem.get("aj", defaut["aj"]))}
        self.lignes[nom] = {"v": v, "cat": cat, "cov": not ajustable}
        ttk.Label(self.frm_fact, text=nom).grid(row=r, column=0, padx=4, pady=1, sticky="w")
        if cat:
            ttk.Label(self.frm_fact, text="Qualitatif").grid(row=r, column=1, padx=4, sticky="w")
        else:
            ttk.Combobox(self.frm_fact, textvariable=v["loi"], state="readonly", width=26, values=[l for l, _ in LOIS_MC]).grid(row=r, column=1, padx=4, pady=1, sticky="w")
        ttk.Entry(self.frm_fact, textvariable=v["m"], width=12).grid(row=r, column=2, padx=4)
        e = ttk.Entry(self.frm_fact, textvariable=v["s"], width=12, state="disabled" if cat else "normal")
        e.grid(row=r, column=3, padx=4)
        if ajustable:
            ttk.Checkbutton(self.frm_fact, variable=v["aj"]).grid(row=r, column=4, padx=4)
        ttk.Label(self.frm_fact, text=info, foreground="#666666").grid(row=r, column=5, padx=4, sticky="w")

    def _rafraichir_taguchi(self, fam):
        ttk = self.app.ttk
        p = fam.plan
        reps = [fam.lb_rep.get(i) for i in fam.lb_rep.curselection()]
        self.cb_rep.configure(values=[], state="disabled")
        self.v_rep.set("")
        self.v_txt.set("Plan de Taguchi : réponses utilisées : %s ; rapport signal/bruit : %s (réglages de l'onglet Analyse du plan). La simulation tire les niveaux de chaque facteur "
                       "et calcule le RSB et la moyenne avec le modèle additif de l'analyse. L'optimisation robuste et la tolérance inverse ne s'appliquent pas à ce type de plan."
                       % (", ".join(reps) if reps else "aucune sélectionnée", fam.v_rsb.get()))
        for j, t in enumerate(["Facteur", "Proportion de chaque niveau (en %)"]):
            ttk.Label(self.frm_fact, text=t, font=("TkDefaultFont", 9, "bold")).grid(row=0, column=j, padx=4, sticky="w")
        for i, f in enumerate(p.facteurs):
            nom, niv = f["nom"], [str(x) for x in f["niveaux"]]
            mem = self.memo.get((self.cle_cour, nom)) or {}
            v = {"p%d" % q: self.app.tk.StringVar(value=mem.get("p%d" % q, fmt_nombre(100 / len(niv), 4))) for q in range(len(niv))}
            self.lignes[nom] = {"v": v, "taguchi": True, "niv": niv}
            ttk.Label(self.frm_fact, text=nom).grid(row=i + 1, column=0, padx=4, pady=1, sticky="w")
            cad = ttk.Frame(self.frm_fact)
            cad.grid(row=i + 1, column=1, sticky="w")
            for q, nv in enumerate(niv):
                ttk.Label(cad, text=nv).pack(side="left", padx=(4, 2))
                ttk.Entry(cad, textvariable=v["p%d" % q], width=7).pack(side="left", padx=(0, 6))
            self._lier_proportions(v, len(niv))

    @staticmethod
    def _lier_proportions(v, n):
        """Le total des proportions d'un facteur reste égal à 100 % : modifier un niveau répartit le reste sur les autres
        (avec deux niveaux, l'autre vaut 100 − x ; sinon les autres gardent leurs proportions relatives)."""
        garde = {"actif": False}

        def maj(q):
            def f(*_):
                if garde["actif"]:
                    return
                try:
                    x = float(v["p%d" % q].get().replace(",", ".").strip())
                except ValueError:
                    return
                if not 0 <= x <= 100:
                    return
                autres = [r for r in range(n) if r != q]
                try:
                    cur = [max(0.0, float(v["p%d" % r].get().replace(",", ".").strip())) for r in autres]
                except ValueError:
                    cur = [1.0] * len(autres)
                somme = sum(cur)
                nouv = [(100 - x) * c / somme if somme > 0 else (100 - x) / len(autres) for c in cur]
                garde["actif"] = True
                try:
                    for r, val in zip(autres, nouv):
                        v["p%d" % r].set(fmt_nombre(val, 4))
                finally:
                    garde["actif"] = False
            return f
        for q in range(n):
            v["p%d" % q].trace_add("write", maj(q))

    # ------------------------------------------------------------------ calculs
    def _nombre(self, var, nom, obligatoire=False):
        v = lire_nombre(var.get(), nom)
        if v is None and obligatoire:
            raise ErreurDOE("Saisir %s." % nom)
        return v

    def _params(self, commande):
        fam = self._fam()
        if fam.plan is None:
            raise ErreurDOE("Générer d'abord un plan dans l'onglet « %s »." % FAMILLES[fam.cle]["titre"])
        if fam.cle == "taguchi":
            return self._params_taguchi(fam, commande)
        rep = self.v_rep.get()
        if rep not in fam.plan.reponses:
            raise ErreurDOE("Choisir une réponse.")
        if fam.plan.nb_renseignes(rep) < 3:
            raise ErreurDOE("La réponse « %s » doit être renseignée pour au moins 3 essais." % rep)
        p = fam._params_modele_sans_reponse()
        p["reponse"] = rep
        covs = [c for c in p.get("covariables", []) if c != rep]
        if covs:
            p["covariables"] = covs
        else:
            p.pop("covariables", None)
        facteurs, cov_lois = [], []
        for nom, l in self.lignes.items():
            v = l["v"]
            if l["cat"]:
                pc = self._nombre(v["m"], "la proportion du premier niveau de « %s »" % nom, True)
                if not 0 <= pc <= 100:
                    raise ErreurDOE("« %s » : la proportion du premier niveau doit être comprise entre 0 et 100 %%." % nom)
                facteurs.append({"nom": nom, "p1": pc / 100, "ajustable": bool(v["aj"].get())})
                continue
            loi = code_de(v["loi"].get(), LOIS_MC)
            ecart = self._nombre(v["s"], "l'écart-type de « %s »" % nom, loi != "fixe")
            d = {"nom": nom, "loi": loi, "moyenne": self._nombre(v["m"], "la moyenne de « %s »" % nom, True), "ecart": 0.0 if ecart is None else ecart}
            if d["ecart"] is not None and d["ecart"] < 0:
                raise ErreurDOE("« %s » : l'écart-type doit être positif ou nul." % nom)
            if l["cov"]:
                cov_lois.append(d)
            else:
                d["ajustable"] = bool(v["aj"].get())
                facteurs.append(d)
        p["facteurs"] = facteurs
        if cov_lois:
            p["covariables_lois"] = cov_lois
        self._options_communes(p)
        if commande == "robuste":
            p["objectif"] = code_de(self.v_obj.get(), OBJECTIFS_ROBUSTE)
        if commande == "tolerance":
            c = self._nombre(self.v_cpk, "le Cpk visé", True)
            if c <= 0:
                raise ErreurDOE("Le Cpk visé doit être strictement positif.")
            p["cpk_cible"] = c
        return p

    def _params_taguchi(self, fam, commande):
        if commande != "montecarlo":
            raise ErreurDOE("L'optimisation robuste et la tolérance inverse ne s'appliquent pas aux plans de Taguchi.")
        p = fam._params_taguchi()
        facteurs = []
        for nom, l in self.lignes.items():
            props = []
            for q in range(len(l["niv"])):
                x = self._nombre(l["v"]["p%d" % q], "la proportion du niveau « %s » de « %s »" % (l["niv"][q], nom), True)
                if x < 0:
                    raise ErreurDOE("« %s » : les proportions doivent être positives." % nom)
                props.append(x)
            if sum(props) <= 0:
                raise ErreurDOE("« %s » : au moins un niveau doit avoir une proportion non nulle." % nom)
            facteurs.append({"nom": nom, "proportions": props})
        p["facteurs"] = facteurs
        self._options_communes(p)
        return p

    def _options_communes(self, p):
        n = self._nombre(self.v_n, "le nombre de tirages", True)
        if n != int(n) or not 100 <= n <= 200000:
            raise ErreurDOE("Le nombre de tirages doit être un entier compris entre 100 et 200 000.")
        p["n_tirages"] = int(n)
        g = self._nombre(self.v_graine, "la graine")
        if g is not None:
            p["graine"] = int(g)
        p["bruit"] = bool(self.v_bruit.get())
        for cle, var, nom in (("lsl", self.v_lsl, "la limite inférieure"), ("usl", self.v_usl, "la limite supérieure"), ("cible", self.v_cible, "la cible")):
            x = self._nombre(var, nom)
            if x is not None:
                p[cle] = x
        if "lsl" in p and "usl" in p and p["lsl"] >= p["usl"]:
            raise ErreurDOE("La limite inférieure doit être inférieure à la limite supérieure.")

    def lancer(self, commande):
        from tkinter import messagebox
        try:
            p = self._params(commande)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self.zone.famille = self._fam()
        self.app.lancer(self.zone, commande, p)

    def appliquer_robuste(self):
        from tkinter import messagebox
        o = self.dernier_optimum
        if not o:
            messagebox.showinfo(TITRE, "Aucun réglage robuste disponible : lancer d'abord l'optimisation robuste.")
            return
        fam = self._fam()
        if fam.plan is None:
            return
        niveaux = {f["nom"]: f.get("niveaux") for f in fam.plan.facteurs}
        for nom, val in o.items():
            l = self.lignes.get(nom)
            if l is None or l.get("taguchi"):
                continue
            if l["cat"]:
                nv = niveaux.get(nom) or []
                l["v"]["m"].set("100" if nv and str(val) == str(nv[0]) else "0")
            elif not isinstance(val, str):
                l["v"]["m"].set(fmt_nombre(val, 8))
        self.app.statut("Moyennes remplacées par le réglage robuste ; relancer la simulation pour le vérifier.")

    def reinitialiser(self):
        self.dernier_optimum = None
        self.memo = {}
        for v, d in ((self.v_lsl, ""), (self.v_usl, ""), (self.v_cible, ""), (self.v_cpk, "1,33"), (self.v_n, "10000"), (self.v_graine, "12345")):
            v.set(d)
        self.v_bruit.set(True)
        self.v_obj.set(OBJECTIFS_ROBUSTE[0][0])
        self.zone.reinitialiser()
        self.rafraichir()


# =============================================================================
#  Aide
# =============================================================================
TEXTE_AIDE = """\
Démarche Générale :
Chaque famille de plans suit les mêmes étapes, dans les sous-onglets :
  1. Plan : définir les facteurs, choisir les options, générer la matrice d'essais, puis saisir les réponses mesurées
     (double-clic dans une cellule marquée ✎, ou « Saisir ou coller des réponses… »). Des valeurs copiées depuis un tableur se collent aussi
     directement dans le tableau : clic droit sur une cellule de réponse, « Coller à partir de cette cellule » (une colonne ou un bloc de cellules),
     ou Ctrl+V après avoir sélectionné une ligne et choisi la réponse ; dans la fenêtre de saisie, clic droit ou bouton « Coller ».
     Un plan exporté en CSV puis complété dans un tableur se réintègre par « Importer un plan complété… » (fichier csv, txt, tsv ou classeur .xlsx ;
     si le classeur a plusieurs feuilles, le programme demande laquelle lire ; rattachement par ordre standard,
     colonnes du plan reconnues et vérifiées). Si un plan est déjà affiché et que le fichier décrit un autre plan (autres facteurs, autres essais),
     le programme propose de le remplacer par celui du fichier (facteurs, essais, options et tableau « Facteurs » mis à jour) : les facteurs ne sont
     jamais pris pour des réponses. Avant un import, si le rapport en cours contient des informations, le programme demande s'il
     faut les conserver ou les effacer. Si le fichier correspond au plan affiché, seules les réponses sont ajoutées. 
     Sans plan affiché, le plan est reconstruit à partir du fichier (sans alias ni générateurs d'origine). 
     Les en-têtes d'autres logiciels sont reconnus (OrdreStd, OrdEssai, Blocs, PtCentr : 1 = point du plan, 0 = point central). 
     Pour Taguchi, le plan est reconstruit depuis le fichier (facteurs et niveaux lus dans les colonnes) ; les interactions déclarées à la création sont
     retrouvées grâce à la ligne « # Interactions : … » qui termine le CSV exporté (ligne de commentaire, ignorée comme donnée : la conserver telle quelle
     dans le tableur) ; la ligne « # Difficulté : … » (facteurs moyens ou difficiles à changer) est relue de la même façon ; sans ces lignes, déclarer
     les interactions dans « Interactions à étudier » avant d'analyser et régler la colonne « Changement du niveau ». Pour un mélange, les composants sont
     reconnus dans le fichier (colonnes dont la somme vaut 1 sur chaque ligne).
  2. Analyse : choisir la réponse et le modèle ; le programme fournit l'ANOVA, les effets, les graphiques, les équations et le diagnostic des résidus.
     Sans degré de liberté pour l'erreur, les effets sont évalués par la méthode de Lenth et les intervalles ne sont pas calculables.
  3. Graphiques du modèle (factoriel, surface, mélange) : lignes de niveau, surface 3D ou diagramme ternaire.
  4. Prévision et optimisation : prévision avec intervalles, puis recherche des réglages optimaux.
Chaque résultat se copie vers Writer (tableaux) ou Calc (cellules) par les boutons « Copier… » placés au-dessus.


Familles de Plans :
  Criblage  : Le criblage (screening) sert en début d'étude, quand de nombreux facteurs sont candidats et qu'on veut savoir lesquels comptent vraiment,
              sans chercher à les quantifier finement. On y accepte de sacrifier les interactions pour tester un maximum de facteurs avec un minimum 
              d'essais. Les plans de Plackett-Burman (8 à 32 essais) étudient jusqu'à N − 1 facteurs en N essais, mais leurs effets principaux sont 
              partiellement confondus avec des interactions. 
              Les fractions 2^(k−p) offrent la même idée avec une structure d'alias plus lisible. 
              Parmi les tables à 2 niveaux, seuls les multiples de 8 permettent d'étudier des interactions (les tables L12 ou L20 ne le permettent pas). 
              Et, si le plan n'a plus de degré de liberté pour estimer l'erreur, le programme évalue les effets par la méthode de Lenth. 
              On retient ensuite les quelques facteurs les plus influents, que l'on étudie précisément avec un plan factoriel puis un plan de surface.
  
  Factoriel : Un plan factoriel fait varier tous les facteurs en même temps, à 2 niveaux (bas et haut). 
              Le plan complet teste toutes les combinaisons (2^k essais) : il estime tous les effets principaux et toutes les interactions, mais 
              le nombre d'essais double à chaque facteur ajouté. 
              Le plan fractionnaire n'en réalise qu'une fraction (ex : la moitié ou le quart), choisie par des générateurs. 
              Le prix à payer est la confusion : certains effets deviennent indiscernables (alias). 
              La résolution résume le risque en : 
              - III, des effets principaux sont confondus avec des interactions ; 
              - IV, les interactions sont confondues entre elles ; 
              - V et plus, la confusion est sans gravité. 
              Les points centraux détectent une courbure, les répétitions affinent l'erreur, et les blocs isolent une source de variation connue 
              (lot de matière, équipe, journée...). 
              Le type « 3 niveaux » ajoute un niveau milieu à certains facteurs pour étudier les effets quadratiques.
  
  Taguchi   : Les tableaux orthogonaux de Taguchi (L4 à L32) permettent d'étudier beaucoup de facteurs avec très peu d'essais, avec 2, 3 ou 5 niveaux
              par facteur, et de mélanger des facteurs à 2 et 3 niveaux dans un même plan. 
              Chaque colonne du tableau reçoit un facteur, et les colonnes restantes peuvent recevoir des interactions déclarées à l'avance ou rester 
              libres pour estimer l'erreur. Le programme choisit le plus petit tableau qui convient. 
              
              Ce qui distingue Taguchi, c'est le rapport signal/bruit : il mesure en une seule valeur la performance et la régularité de la réponse
              (plus grand, plus petit, valeur cible…). On cherche ensuite les niveaux de chaque facteur qui le maximisent, ce qui rend le procédé 
              robuste face aux variations qu'on ne maîtrise pas. 
              L'analyse fournit l'ANOVA, la contribution de chaque facteur, les niveaux optimaux, l'équation du modèle (RSB et moyenne) et un intervalle
              de confirmation à vérifier par un essai. 
              L'équation est la constante plus l'effet du niveau choisi pour chaque terme retenu ; quand tous les facteurs retenus ont deux niveaux, 
              elle est aussi donnée en variables codées (−1 / +1).
              Difficulté des changements : la colonne « Changement du niveau » précise si un facteur est facile, moyen ou difficile à modifier d'un essai 
              à l'autre (la chauffe d'un four, une cuve à vider, un % de diluant…). Les facteurs difficiles sont placés dans les colonnes du tableau qui 
              changent le moins de niveau (souvent la première colonne ne change qu'une fois), ce qui réduit le nombre de réglages à refaire si les essais
              sont exécutés dans l'ordre standard ; avec l'ordre aléatoire, le classement n'a pas d'effet sur l'ordre des essais. Les interactions demandées
              peuvent empêcher de respecter strictement le classement : le plan l'indique. Un plan importé n'a plus ces informations de construction.
  
  Surface   : Plans Composites Vs Plans de Box-Behnken : ils ont pour objectif de modélisation - d'obtenir un polynôme de second degré.
                Avantages - Plans Composites : ce sont des extensions des plans factoriels à 2 niveaux ;
                                               ils ont une meilleure précision sur les coefficients ;
                                               ils comportent moins d'essais pour les plans de plus de 4 facteurs.
                Les composites centrés peuvent être construit par étapes : on commence par le plan factoriel, puis on complète seulement si une
                courbure apparaît. Trois variantes, qui diffèrent par la place des points axiaux (distance α du centre, en unités codées) :
                  · Circonscrit (CCC) : les points axiaux sont au-delà des niveaux bas et haut saisis (α > 1) ; le domaine étudié est donc plus large
                    que celui saisi, et chaque facteur prend 5 niveaux. C'est la variante la plus précise, si les réglages extrêmes soient réalisables.
                  · À faces centrées (CCF) : les points axiaux sont au centre des faces du cube (α = 1) ; ils restent dans les limites saisies, 
                    et chaque facteur ne prend que 3 niveaux (bas, milieu, haut). C'est le bon choix quand on ne peut pas dépasser les limites.
                  · Inscrit (CCI) : les niveaux saisis sont les limites extrêmes (les points axiaux) ; la partie factorielle est réduite pour rester à
                    l'intérieur ; 5 niveaux par facteur. À préférer si les limites saisies ne peuvent absolument pas être dépassées.
                Le choix de α fixe les propriétés du plan : « rotatable » (même précision à distance égale du centre, valeur usuelle), « orthogonal » 
                (effets estimés indépendamment) ou valeur personnalisée. 
                                               
                Avantages - Box-Behnken : moins d'essais à réaliser pour 3 et 4 facteurs ;
                                          pas d'essais aux positions extrêmes du domaine ;
                                          aspect séquentiel permettant d'introduire successivement les facteurs ;
                                          plus facile à réaliser (3 niveaux par facteur).
                Box-Behnken est un plan à 3 niveaux par facteur (bas, milieu, haut) construit sur les milieux des arêtes du cube, plus des points 
                centraux ; il n'y a aucun essai aux sommets du cube (là où tous les facteurs sont extrêmes en même temps). Il demande moins d'essais 
                qu'un composite et convient quand les combinaisons extrêmes sont irréalisables ou dangereuses ; en revanche on ne peut pas l'obtenir
                par étapes à partir d'un plan factoriel, et il n'explore pas les coins du domaine. De 3 à 5 facteurs.
  
              Les points centraux servent à estimer l'erreur pure et la courbure ; la valeur usuelle est proposée si le champ est vide.
              Un modèle du 2nd degré (quadratique) est proposé par défaut ; un plan de surface n'est réalisable que si les facteurs sont quantitatifs.
                             
  Mélange   : Les composants sont des proportions qui totalisent toujours 100 % : augmenter l'un revient à diminuer les autres. 
              On ne peut donc pas faire varier les facteurs indépendamment. Ainsi, on étudie la réponse en fonction de la composition. 
              Les bornes basse et haute saisies limitent la part de chaque composant. 
              
              3 types de plans existent : 
              - le réseau simplexe, qui répartit les essais régulièrement sur le domaine des compositions ; 
              - le centroïde simplexe, qui teste les composants purs, les mélanges à parts égales et le centre ;
              - et les sommets extrêmes, à choisir quand des bornes supérieures réduisent le domaine. 
              
              Le modèle de Scheffé (linéaire à cubique) remplace le modèle usuel : il n'a pas de constante, et ses termes croisés décrivent les 
              synergies ou antagonismes entre composants. 
              Le diagramme ternaire montre la réponse sur le domaine, 
              et l'optimisation propose la composition idéale.

  Pour mieux situer ces plans, voici la démarche habituelle : criblage pour éliminer les facteurs sans effet, factoriel pour mesurer effets et 
  interactions, surface pour trouver l'optimum. 
  Mélange et Taguchi sont des cas particuliers : 
  - le 1er quand les facteurs sont des proportions, 
  - le 2nd quand on cherche la robustesse avec un minimum d'essais.


Saisie des Nombres :
  La virgule et le point sont acceptés comme séparateur décimal. Dans un plan de Taguchi, les niveaux d'un facteur sont séparés par des points-virgules.


Résolution :
  Dans un plan de résolution IV (caractérisation), il peut rester des ambiguïtés dues à des confusions d'actions entre interactions.
  Pour lever le doute, on peut appliquer le principe d'hérédité :
       "pour qu'une interaction soit active, il faut qu'au moins un des facteurs qui la composent soit actif" ;
       ainsi plus les facteurs qui composent une interaction sont actifs, plus l'interaction a des chances d'être elle-même active
       (attention ce principe est une généralité qui accepte des exceptions).


Plan Aléatoire :
  L'ordre d'exécution est aléatoire par défaut, pour éviter qu'un facteur parasite qui dérive dans le temps (usure, température, opérateur…)
  ne se confonde avec l'effet d'un facteur étudié.


Plans à 3 niveaux et plans mixtes (onglet Factoriel) :
  Le type « Plan complet à 2 et 3 niveaux » teste tous les assemblages de niveaux. La colonne « 3 niv. » du tableau des facteurs indique, pour chaque
  facteur, s'il est étudié à 3 niveaux (niveau bas, milieu calculé automatiquement, niveau haut) ou à 2 niveaux (bas et haut). Cocher une case bascule 
  automatiquement le type sur ce plan ; tout décocher revient au plan complet. Les cases sont inactives pour un plan fractionnaire.

  Tous les facteurs cochés : plan 3^k (27 essais pour 3 facteurs) ; une partie seulement : plan mixte, par exemple 2 × 3 × 3 (18 essais).
  - Seuls les facteurs quantitatifs peuvent avoir 3 niveaux ; un facteur qualitatif reste à 2 niveaux. Limites : 6 facteurs et 729 essais de base.
  - Le nombre d'essais augmente très vite (3^k) : ces plans conviennent surtout pour 2 à 4 facteurs. 
    Pour étudier une courbure à moindre coût, préférer un plan de surface (composite à faces centrées, Box-Behnken) ; 
    et pour une fraction de plan à 3 niveaux, utiliser un tableau de Taguchi (L9, L18, L27).
  - Les répétitions et les points centraux supplémentaires sont possibles. Les blocs ne le sont que si leur nombre divise le nombre de répétitions
    (chaque bloc contient alors des répétitions complètes).
  - Analyse : les modèles proposés sont « Linéaire », « Linéaire et interactions à 2 facteurs », « Linéaire et carrés » et « Quadratique complet ». 
    Un terme quadratique n'existe que pour les facteurs à 3 niveaux ; il mesure la courbure de la réponse par rapport à ce facteur. 
    Les effets sont lus dans les coefficients ; 
    le Pareto est celui des coefficients standardisés. Les graphiques d'effets montrent la moyenne de la réponse à chacun des 3 niveaux, 
    et les graphiques du modèle donnent lignes de niveau et surfaces.
  - Un plan complet à 3 niveaux exporté, complété dans un tableur puis réimporté est reconnu automatiquement (milieu situé au centre du domaine).


Points centraux et répétitions :
  Un point central est un essai où tous les facteurs quantitatifs sont réglés au milieu de leur domaine (niveau 0 en unités codées, entre le
  niveau bas et le niveau haut). C'est une forme de répétition : les points centraux sont tous réalisés dans les mêmes conditions, donc leur
  dispersion mesure l'erreur expérimentale pure. Ils servent à :
  - détecter une courbure : un plan à 2 niveaux ne modélise que des droites ; si la réponse au centre s'écarte de la moyenne des essais aux
    sommets, le terme « Courbure (points centraux) » est significatif et un modèle du premier degré ne suffit pas (envisager un plan de surface) ;
  - estimer l'erreur pure et tester le manque d'ajustement du modèle, avec des degrés de liberté supplémentaires pour l'erreur ;
  - contrôler la stabilité du procédé : répartis dans le temps (ou entre les blocs), ils révèlent une dérive.

  La courbure n'est pas un facteur : elle figure dans l'ANOVA et les coefficients, mais pas dans le Pareto.
  Ils ne modifient pas l'estimation des effets des facteurs. Ils exigent des facteurs tous quantitatifs (pas de centre pour un facteur qualitatif).
  Différence avec les répétitions du plan : une répétition refait tous les essais du plan, ce qui améliore la précision de tous les effets et fournit
  aussi une erreur pure, mais coûte autant d'essais que le plan de base ; des points centraux n'ajoutent que quelques essais et sont les seuls à
  révéler une courbure. Un plan à 2 niveaux avec 3 à 5 points centraux est un bon compromis. En surface de réponse, les points centraux sont
  proposés par défaut (champ vide = valeur usuelle) et leur répétition sert à estimer l'erreur pure.

  Les points centraux concernent l'ensemble des facteurs à la fois (tous au milieu de leur domaine) et sont tirés au hasard parmi les autres essais.
  Combien en prévoir ? Un plan fractionnaire saturé (par exemple 2^(4−1), 8 essais pour 8 paramètres) n'a aucun degré de liberté pour l'erreur : sans
  répétition, on ne peut pas dire si un effet est significatif. Les points centraux, réalisés dans les mêmes conditions, fournissent cette erreur.
  Le bouton « Calculer le nombre… » (criblage fractionnaire et factoriel à 2 niveaux, à côté du champ « Points centraux ») cherche le plus petit nombre
  de points centraux qui donne une puissance suffisante pour détecter un effet donné. Mode d'emploi :
    - Définir d'abord le plan (nombre de facteurs, type, fraction, répétitions, blocs) ; le calcul en tient compte.
    - Cliquer sur « Calculer le nombre… », puis saisir l'effet minimal à détecter (différence de réponse entre le niveau haut et le niveau bas d'un
      facteur, dans l'unité de la réponse), l'écart-type σ de la mesure (connu par l'expérience ou un essai préalable) et la puissance visée (0,80 en
      général) ; le risque α est celui du haut de la fenêtre.
    - « Calculer » donne le nombre minimal de points centraux et le tableau des puissances ; « Utiliser ce nombre » le reporte dans le champ « Points
      centraux ». Cliquer ensuite sur « Générer le plan ».
    Exemple : plan fractionnaire 2^(4−1) (8 essais), effet 0,75, σ = 0,2, puissance 0,80 → 4 points centraux (puissance réelle 0,926), soit 12 essais.


Blocs (criblage fractionnaire et factoriel) :
  Quand les essais ne peuvent pas être réalisés dans des conditions identiques (jours, lots matière, opérateurs, machines…), on les répartit en blocs. 
  Ainsi, un bloc est une source potentielle de variation que l'on isole, sans chercher à en étudier l'effet.

  La colonne « Bloc » du plan indique le bloc de chaque essai ; ceux d'un même bloc sont exécutés ensemble (l'aléa joue à l'intérieur de chaque bloc).
  - Avec des répétitions, si le nombre de blocs divise le nombre de répétitions, chaque bloc contient une ou plusieurs répétitions complètes du plan
    (par exemple 2 répétitions en 2 blocs : une répétition par bloc) ; aucun effet n'est alors confondu avec les blocs.
  - Si le nombre de blocs est un multiple du nombre de répétitions (par exemple 1 répétition en 2 ou 4 blocs), chaque répétition est découpée en blocs
    (puissance de 2) : le programme confond les blocs avec des interactions d'ordre élevé, peu probables, pour que les effets principaux et les
    interactions simples restent estimables ; les effets confondus sont rappelés dans la description du plan.
  - Les points centraux sont répartis entre les blocs.

  Dans l'analyse, le bloc est pris en compte dans le modèle et dans l'ANOVA, toujours conservé lors de la réduction du modèle,
  l'équation est donnée en moyenne sur les blocs, puis bloc par bloc. Le bloc n'est pas un facteur : ainsi, il n'apparaît ni dans le Pareto
  ni dans les graphiques d'effets.
  Les blocs ne sont pas proposés pour Plackett-Burman, Taguchi, surface et mélange.


Risque α et réduction du modèle :
  Le risque α indiqué en haut de la fenêtre est unique : il s'applique aux tests, aux intervalles et au seuil de la réduction du modèle
  (la case « Réduire le modèle » est présente dans les analyses de criblage, factoriel, surface et mélange).

Covariables :
  Une covariable est une variable numérique mesurée à chaque essai, que l'on ne règle pas mais qui peut influencer la réponse ;
  par exemple : la température ambiante, l'hygrométrie...
  Pour en utiliser une, coller ou importer la colonne avec les réponses, puis la sélectionner dans la liste « Covariable(s) »
  de l'onglet « 2. Analyse » (sélection multiple). Elle entre dans le modèle comme un terme à part, sans interaction ni niveaux : son coefficient
  est exprimé dans l'unité de la covariable. Elle figure dans l'ANOVA (ligne « Covariables »), dans les coefficients et dans l'équation, mais pas
  dans le Pareto ni dans les graphiques d'effets. Elle peut être retirée à la réduction du modèle si elle n'est pas significative.
  Quand le modèle initial est saturé (aucun degré de liberté pour l'erreur), le programme retire d'abord le terme qui contribue le moins, en
  respectant la hiérarchie, jusqu'à retrouver un degré de liberté, puis applique la réduction pas à pas habituelle. Les prévisions et
  l'optimisation fixent la covariable à sa valeur moyenne.


Graine : la graine est un nombre entier qui initialise le tirage au hasard de l'ordre d'exécution.
  Avec la même graine, les mêmes facteurs et les mêmes options, on obtient toujours exactement le même plan, dans le même ordre :
  c'est ce qui permet de régénérer un plan identique, par exemple avant d'importer un plan exporté puis complété.

  Sans graine (champ vide), un ordre différent est tiré à chaque génération. La valeur choisie n'a aucune importance en elle-même :
  aucune graine n'est meilleure qu'une autre ; il suffit de la noter pour pouvoir refaire le même plan.


Simulation Monte-Carlo :
  La simulation permet de mesurer comment la variabilité des facteurs (réglages, dérives, tolérances) se transmet à la réponse. Il reprend le modèle
  de l'onglet Analyse du plan choisi (même modèle, même réduction, mêmes covariables) et l'évalue directement : le plan doit donc avoir des réponses
  renseignées.
  
  Pour chaque facteur, choisir une loi (normale, uniforme, triangulaire, normale tronquée au domaine expérimenté, ou fixe) et saisir sa moyenne et son
  écart-type en valeurs réelles ; pour une loi uniforme ou triangulaire, l'écart-type fixe la largeur de la loi. Un facteur qualitatif se règle par
  la proportion de son premier niveau ; les composants d'un mélange sont tirés puis ramenés à une somme égale à 1.
  
  La case « Ajouter le bruit résiduel du modèle » ajoute à chaque tirage un écart aléatoire d'écart-type S (l'écart-type résiduel de l'analyse) :
  sans elle, seule la variabilité des facteurs est simulée et la dispersion de la réponse est sous-estimée. La graine rend la simulation reproductible.
  
  - Simuler : statistiques de la réponse (moyenne, écart-type, percentiles), histogramme, et, si des limites de spécification sont saisies,
    pourcentage et ppm hors spécification, Cp et Cpk. Le Cpk est calculé avec la moyenne et l'écart-type de la réponse simulée.
    Le tableau « Contribution à la variance » donne la part de la variance de la réponse due à chaque facteur seul, aux interactions et au bruit :
    il indique les facteurs à maîtriser en priorité. Le tableau « Facteurs hors du domaine » signale la part des tirages qui sortent de la zone
    expérimentée : le modèle y extrapole et les résultats sont alors peu fiables.
  
  - Optimisation robuste : cherche les moyennes des facteurs cochés « Ajustable » pour maximiser le Cpk, minimiser la perte quadratique (fonction perte
    de Taguchi) E[(Y − cible)²] ou minimiser l'écart-type de la réponse, les écarts-types saisis restant inchangés. Les moyennes sont limitées de façon
    que les tirages restent dans le domaine expérimenté. Le résultat compare le réglage actuel et le réglage robuste sur les mêmes tirages ; le bouton
    « Reprendre le réglage robuste comme moyennes » reporte ce réglage dans le tableau pour le simuler. Un essai de confirmation reste nécessaire.
  
  - Tolérance inverse : pour un Cpk visé, donne les écarts-types maximaux admissibles, d'une part si tous les écarts-types varient dans la même
    proportion, d'autre part facteur par facteur (les autres restant à leur valeur saisie). Si le Cpk visé n'est pas atteignable même avec des
    facteurs parfaitement maîtrisés, le résultat l'indique : il faut alors agir sur la moyenne ou sur le bruit résiduel.
  
  Plans de Taguchi : les facteurs n'ont que quelques niveaux, sans loi continue. On saisit alors la proportion d'utilisation de chaque niveau (en %) ;
  les proportions d'un même facteur sont liées (leur total reste égal à 100 %) : modifier un niveau met les autres à jour. La simulation tire les niveaux
  selon ces proportions. Elle calcule le rapport signal/bruit (RSB) et la moyenne avec le modèle additif de l'analyse (termes conservés après regroupement),
  avec le bruit résiduel de ces analyses si la case est cochée. Les limites de spécification s'appliquent à la moyenne prévue. Les dispersions obtenues sont
  celles du RSB et de la moyenne prévus, sans la dispersion entre répétitions d'un même essai.
  L'optimisation robuste et la tolérance inverse ne sont pas proposées pour ce type de plan.
  Les résultats sont ajoutés au rapport comme les autres.

Nouveau projet / Effacer l'onglet :
  « Nouveau projet » efface tout : plans, facteurs, interactions, options, réponses, résultats, simulation et rapport (le risque α revient à 0,05).
  « Effacer l'onglet » ne vide que l'onglet affiché : plan, facteurs, options, réponses et résultats d'un plan (ses résultats sont aussi retirés du rapport),
  réglages et résultats de la simulation Monte-Carlo, ou contenu du rapport. Une confirmation est demandée.

Rapport & Projet :
  Chaque résultat calculé est ajouté au rapport. L'onglet Rapport permet de choisir les résultats à inclure et d'exporter un rapport PDF. 
  Le projet complet (plans, réponses et résultats) s'enregistre dans un fichier « .proj » et peut être rouvert plus tard.
"""


class EcranAccueil:
    def __init__(self, root):
        import tkinter as tk
        from tkinter import ttk
        self.win = tk.Toplevel(root)
        self.win.overrideredirect(True)
        cadre = tk.Frame(self.win, background="white", highlightbackground="#1f4e8c", highlightthickness=2)
        cadre.pack(fill="both", expand=True)
        self.img = None
        try:
            if ICONE.is_file():
                self.img = charger_image(ICONE, 140, 140)
                tk.Label(cadre, image=self.img, background="white").pack(padx=40, pady=(26, 6))
        except Exception:
            pass
        tk.Label(cadre, text="DOE", font=("TkDefaultFont", 22, "bold"), foreground="#1f4e8c", background="white").pack()
        tk.Label(cadre, text="Plans d'expériences", font=("TkDefaultFont", 11), background="white").pack(pady=(0, 6))
        self.lbl = tk.Label(cadre, text="Chargement...", background="white", foreground="#555555")
        self.lbl.pack(pady=(4, 20))
        self.win.update_idletasks()
        w, h = self.win.winfo_reqwidth(), self.win.winfo_reqheight()
        self.win.geometry(f"{w}x{h}+{(self.win.winfo_screenwidth() - w) // 2}+{(self.win.winfo_screenheight() - h) // 3}")
        self.win.update()

    def message(self, t):
        self.lbl.configure(text=t)
        self.win.update()

    def fermer(self):
        self.win.destroy()


# =============================================================================
#  Application
# =============================================================================
class Application:
    def __init__(self):
        import tkinter as tk
        from tkinter import ttk
        self.tk, self.ttk = tk, ttk
        if EST_WINDOWS:
            try:                                           # texte net sur les écrans à échelle > 100 %
                import ctypes
                ctypes.windll.shcore.SetProcessDpiAwareness(1)
            except Exception:
                pass
        self.root = tk.Tk()
        self.root.withdraw()
        self.root.title(TITRE)
        self._menu_edition_global()
        self.zones = []
        self.journal = []
        self.file = queue.Queue()
        self.occupe = False
        self.chemin_projet = None
        self._empreinte_enreg = None
        self.v_alpha = tk.StringVar(value="0,05")
        accueil = EcranAccueil(self.root)
        debut_accueil = time.time()
        ok, msg = verifier_r()
        accueil.message(msg if not ok else "vers. 2026_12A...")   # version du programme
        try:
            style = ttk.Style()
            if "clam" in style.theme_names():
                style.theme_use("clam")
        except Exception:
            pass
        try:
            if ICONE.is_file():
                self._icone = charger_image(ICONE, 64, 64)
                self.root.iconphoto(True, self._icone)
        except Exception:
            pass
        self._construire()
        self.root.update_idletasks()
        w = min(1700, self.root.winfo_screenwidth() - 60)       # init 1280, puis 1500
        h = min(1200, self.root.winfo_screenheight() - 80)      # init  900, puis  980
        self.root.geometry(f"{w}x{h}+20+10")
        self.root.minsize(900, 640)
        if EST_WINDOWS:
            try:
                self.root.state("zoomed")                  # agrandie au maximum (Windows)
            except Exception:
                pass
        while time.time() - debut_accueil < DUREE_ACCUEIL:
            accueil.win.update()
            time.sleep(0.03)
        accueil.fermer()
        self.root.deiconify()
        self.root.protocol("WM_DELETE_WINDOW", self.quitter)
        self.root.after(100, self._surveiller)
        if not ok:
            from tkinter import messagebox
            messagebox.showwarning(TITRE, msg)
        self.statut(msg if not ok else "Prêt.")

    # ------------------------------------------------------------------ construction
    def _construire(self):
        tk, ttk = self.tk, self.ttk
        haut = ttk.Frame(self.root)
        haut.pack(fill="x", padx=8, pady=(6, 0))
        ttk.Button(haut, text="Nouveau projet", command=self.nouveau).pack(side="left")
        ttk.Button(haut, text="Effacer l'onglet", command=self.effacer_onglet).pack(side="left", padx=4)
        ttk.Button(haut, text="Ouvrir un projet…", command=self.ouvrir).pack(side="left", padx=4)
        ttk.Button(haut, text="Enregistrer le projet…", command=self.enregistrer).pack(side="left")
        ttk.Label(haut, text="Risque α des tests et intervalles :").pack(side="left", padx=(24, 4))
        ttk.Entry(haut, textvariable=self.v_alpha, width=7).pack(side="left")
        bas = ttk.Frame(self.root)
        bas.pack(fill="x", side="bottom")                  # réservée avant le notebook : toujours visible
        self.v_statut = tk.StringVar()
        ttk.Label(bas, textvariable=self.v_statut, anchor="w").pack(side="left", fill="x", expand=True, padx=8, pady=4)
        self.barre = ttk.Progressbar(bas, mode="indeterminate", length=120)
        self.nb = ttk.Notebook(self.root)
        self.nb.pack(fill="both", expand=True, padx=6, pady=6)
        self.familles, self.cadres = {}, {}
        for cle in FAMILLES:
            fam = Famille(self, cle)
            cadre = ttk.Frame(self.nb)
            self.nb.add(cadre, text=FAMILLES[cle]["titre"])
            fam.construire(cadre).pack(fill="both", expand=True)
            self.familles[cle] = fam
            self.cadres[cle] = cadre
        cadre_mc = ttk.Frame(self.nb)
        self.nb.add(cadre_mc, text="Monte-Carlo")
        self.cadre_mc = cadre_mc
        self.page_mc = PageMonteCarlo(self, cadre_mc)
        self.nb.bind("<<NotebookTabChanged>>", lambda e: self.page_mc.rafraichir() if self.nb.select() == str(self.cadre_mc) else None)
        self._page_rapport()
        self.nb.select(self.cadres[ONGLET_DEFAUT])
        aide = ttk.Frame(self.nb)
        self.nb.add(aide, text="Aide")
        t = tk.Text(aide, wrap="word", padx=14, pady=10, background="white", relief="flat")
        t.insert("1.0", TEXTE_AIDE)
        t.configure(state="disabled")
        sb = ttk.Scrollbar(aide, orient="vertical", command=t.yview)
        t.configure(yscrollcommand=sb.set)
        sb.pack(side="right", fill="y")
        t.pack(side="left", fill="both", expand=True)
        self._menu_aide(t)

    def _menu_aide(self, t):
        """Clic droit sur l'aide : copier la sélection, ou tout le texte."""
        tk = self.tk
        menu = tk.Menu(t, tearoff=0)

        def copier():
            try:
                texte = t.get("sel.first", "sel.last")
            except tk.TclError:
                texte = TEXTE_AIDE
            self.root.clipboard_clear()
            self.root.clipboard_append(texte)

        def tout():
            t.tag_add("sel", "1.0", "end-1c")
            t.focus_set()

        def copier_tout():
            self.root.clipboard_clear()
            self.root.clipboard_append(TEXTE_AIDE)
        menu.add_command(label="Copier", command=copier)
        menu.add_command(label="Tout sélectionner", command=tout)
        menu.add_command(label="Copier toute l'aide", command=copier_tout)

        def ouvrir(ev):
            t.focus_set()
            try:
                menu.tk_popup(ev.x_root, ev.y_root)
            finally:
                menu.grab_release()
            return "break"
        t.bind("<Button-3>", ouvrir)
        t.bind("<Button-2>", ouvrir)
        if sys.platform == "darwin":
            t.bind("<Control-Button-1>", ouvrir)
        t.bind("<Control-a>", lambda e: (tout(), "break")[1])

    def _menu_edition_global(self):
        """Clic droit sur n'importe quel champ de saisie ou zone de texte : Couper, Copier, Coller, Tout sélectionner
        (grisés selon l'état du champ). Les zones qui ont leur propre menu le gardent."""
        tk = self.tk
        menu = tk.Menu(self.root, tearoff=0)
        cible = {"w": None}

        def lecture_seule(w):
            try:
                return str(w.cget("state")) in ("disabled", "readonly")
            except tk.TclError:
                return False

        def agir(ev):
            def f():
                w = cible["w"]
                if w is not None:
                    try:
                        w.focus_set()
                        w.event_generate(ev)
                    except tk.TclError:
                        pass
            return f

        def tout():
            w = cible["w"]
            if w is None:
                return
            try:
                if isinstance(w, tk.Text):
                    w.tag_add("sel", "1.0", "end-1c")
                else:
                    w.select_range(0, "end")
                w.focus_set()
            except tk.TclError:
                pass
        menu.add_command(label="Couper", command=agir("<<Cut>>"))
        menu.add_command(label="Copier", command=agir("<<Copy>>"))
        menu.add_command(label="Coller", command=agir("<<Paste>>"))
        menu.add_separator()
        menu.add_command(label="Tout sélectionner", command=tout)

        def ouvrir(e):
            w = e.widget
            cible["w"] = w
            ro = lecture_seule(w)
            if isinstance(w, tk.Text):
                a_sel = bool(w.tag_ranges("sel"))
            else:
                try:
                    a_sel = w.selection_present()
                except (tk.TclError, AttributeError):
                    a_sel = False
            menu.entryconfigure("Couper", state="normal" if (a_sel and not ro) else "disabled")
            menu.entryconfigure("Copier", state="normal" if a_sel else "disabled")
            menu.entryconfigure("Coller", state="disabled" if ro else "normal")
            if not isinstance(w, tk.Text) or not ro:
                w.focus_set()
            try:
                menu.tk_popup(e.x_root, e.y_root)
            finally:
                menu.grab_release()
            return "break"
        for classe in ("Entry", "TEntry", "TCombobox", "Spinbox", "TSpinbox", "Text"):
            for seq in ("<Button-3>",) + (("<Button-2>", "<Control-Button-1>") if sys.platform == "darwin" else ()):
                self.root.bind_class(classe, seq, ouvrir)

    def statut(self, texte):
        self.v_statut.set(texte)

    # ------------------------------------------------------------------ calculs en arrière-plan
    def _alpha(self):
        a = lire_alpha(self.v_alpha.get())
        return a

    def _occuper(self, oui, texte=""):
        self.occupe = oui
        if oui:
            self.barre.pack(side="right", padx=8)
            self.barre.start(12)
            self.statut(texte)
        else:
            self.barre.stop()
            self.barre.pack_forget()

    def lancer_plan(self, fam, commande, params, facteurs):
        if self.occupe:
            self.statut("Un calcul est déjà en cours.")
            return
        self._occuper(True, "Construction du plan…")

        def travail():
            try:
                plan = generer_plan(fam.cle, commande, params, facteurs)
                self.file.put(("plan", fam, plan, None))
            except Exception as e:
                self.file.put(("plan", fam, None, e))
        threading.Thread(target=travail, daemon=True).start()

    def lancer(self, zone, commande, params):
        from tkinter import messagebox
        if self.occupe:
            self.statut("Un calcul est déjà en cours.")
            return
        try:
            alpha = self._alpha()
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        fam = zone.famille
        if fam.plan is None:
            messagebox.showinfo(TITRE, "Générer d'abord un plan.")
            return
        ech = echelle_ecran(self.root)
        self._occuper(True, "Calcul en cours…")
        zone.vider()

        def travail():
            try:
                res = executer_r(fam.plan, commande, params, ech, alpha)
                self.file.put(("res", zone, res, None))
            except Exception as e:
                self.file.put(("res", zone, None, e))
        threading.Thread(target=travail, daemon=True).start()

    def _surveiller(self):
        from tkinter import messagebox
        try:
            while True:
                msg = self.file.get_nowait()
                if msg[0] == "statut":
                    self.statut(msg[1])
                elif msg[0] == "plan":
                    _, fam, plan, err = msg
                    self._occuper(False)
                    if err is not None:
                        self.statut("Échec de la construction du plan.")
                        messagebox.showerror(TITRE, str(err) if isinstance(err, ErreurDOE) else f"Erreur inattendue : {err}")
                    else:
                        fam.recevoir_plan(plan)
                elif msg[0] == "res":
                    _, zone, res, err = msg
                    self._occuper(False)
                    if err is not None:
                        zone.afficher_erreur(str(err) if isinstance(err, ErreurDOE) else f"Erreur inattendue : {err}")
                        self.statut("Échec du calcul.")
                    else:
                        zone.afficher(res)
                        if res.optimum and zone.nom == "montecarlo":
                            self.page_mc.dernier_optimum = res.optimum
                        elif res.optimum:
                            zone.famille.dernier_optimum = res.optimum
                        self.ajouter_journal(zone.famille, zone, res)
                        self.statut(res.conclusion or "Calcul terminé.")
        except queue.Empty:
            pass
        self.root.after(100, self._surveiller)

    # ------------------------------------------------------------------ rapport
    def _page_rapport(self):
        tk, ttk = self.tk, self.ttk
        f = ttk.Frame(self.nb)
        self.cadre_rapport = f
        self.nb.add(f, text="Rapport")
        ttk.Label(f, wraplength=1220, justify="left",
                  text="Tous les résultats sont ajoutés ici. Saisir ensuite le titre, l'auteur et les conclusions du rapport, cliquer dans la colonne « Inclure » pour sélectionner ou pas un résultat (☑ = dans le rapport PDF), ▲ ▼ pour changer l'ordre des résultats dans le rapport, « Retirer » pour supprimer ; et un double-clic pour revoir un résultat.").pack(anchor="w", padx=8, pady=(8, 4))
        cad = ttk.LabelFrame(f, text="Rapport de synthèse PDF")
        cad.pack(fill="x", padx=8, pady=(0, 6))
        haut = ttk.Frame(cad)
        haut.pack(fill="x", padx=6, pady=(6, 2))
        self.v_rap_titre = tk.StringVar(value="Rapport — plans d'expériences")
        self.v_rap_auteur = tk.StringVar()
        ttk.Label(haut, text="Titre").grid(row=0, column=0, sticky="e", padx=4, pady=2)
        ttk.Entry(haut, textvariable=self.v_rap_titre, width=60).grid(row=0, column=1, sticky="w", pady=2)
        ttk.Label(haut, text="Auteur").grid(row=1, column=0, sticky="e", padx=4, pady=2)
        ttk.Entry(haut, textvariable=self.v_rap_auteur, width=40).grid(row=1, column=1, sticky="w", pady=2)
        ttk.Label(cad, text="Conclusions et commentaires (pour le rapport)").pack(anchor="w", padx=10, pady=(6, 0))
        cadre_t = ttk.Frame(cad)
        cadre_t.pack(fill="x", padx=8, pady=(2, 8))
        self.txt_rap = tk.Text(cadre_t, height=6, wrap="word", undo=True)
        sy = ttk.Scrollbar(cadre_t, orient="vertical", command=self.txt_rap.yview)
        self.txt_rap.configure(yscrollcommand=sy.set)
        sy.pack(side="right", fill="y")
        self.txt_rap.pack(side="left", fill="x", expand=True)
        barre = ttk.Frame(f)
        barre.pack(fill="x", padx=8, pady=4)
        for t, c in (("Tout inclure", lambda: self._inclure_tout(True)), ("Ne rien inclure", lambda: self._inclure_tout(False)),
                     ("Revoir", self.revoir), ("Retirer", self.supprimer_entree), ("Tout vider", self.vider_journal)):
            ttk.Button(barre, text=t, command=c).pack(side="left", padx=(0, 4))
        ttk.Button(barre, text="▲ Monter", command=lambda: self.deplacer_journal(-1)).pack(side="left", padx=(14, 3))
        ttk.Button(barre, text="▼ Descendre", command=lambda: self.deplacer_journal(1)).pack(side="left", padx=3)
        ttk.Button(barre, text="Exporter le rapport (PDF)…", command=self.exporter_rapport).pack(side="right")
        cj = ttk.Frame(f)
        cj.pack(fill="both", expand=True, padx=8, pady=6)
        self.arbre_j = ttk.Treeview(cj, columns=("inclus", "heure", "famille", "titre"), show="headings", height=8, selectmode="extended")
        for c, t, w in (("inclus", "Inclure", 60), ("heure", "Date et heure", 150), ("famille", "Famille", 120), ("titre", "Résultat", 600)):
            self.arbre_j.heading(c, text=t)
            self.arbre_j.column(c, width=w, anchor="center" if c == "inclus" else "w", stretch=(c == "titre"))
        sj = ttk.Scrollbar(cj, orient="vertical", command=self.arbre_j.yview)
        self.arbre_j.configure(yscrollcommand=sj.set)
        sj.pack(side="right", fill="y")
        self.arbre_j.pack(side="left", fill="both", expand=True)
        self.arbre_j.bind("<Button-1>", self._clic_journal)
        self.arbre_j.bind("<Double-Button-1>", lambda e: self.revoir() if self.arbre_j.identify_column(e.x) != "#1" else None)
        self.arbre_j.bind("<space>", lambda e: self.basculer())
        self.arbre_j.bind("<Delete>", lambda e: self.supprimer_entree())

    def ajouter_journal(self, fam, zone, res):
        if zone is not None:
            res.zone_nom = zone.nom                   # enregistré dans le projet : permet de réafficher le résultat dans son sous-onglet
        e = EntreeJournal(fam, zone, res)
        self.journal.append(e)
        self._rafraichir_journal()

    def _rafraichir_journal(self, selection=None):
        a = self.arbre_j
        a.delete(*a.get_children())
        for i, e in enumerate(self.journal):
            a.insert("", "end", iid=str(i), values=("☑" if e.inclus else "☐", e.heure.replace("T", " "), FAMILLES[e.famille.cle]["titre"][3:], e.res.titre))
        if selection:
            a.selection_set([str(i) for i in selection])
            a.see(str(selection[0]))

    def _clic_journal(self, event):
        """Clic dans la colonne « Inclure » : coche ou décoche le résultat."""
        a = self.arbre_j
        if a.identify_region(event.x, event.y) != "cell" or a.identify_column(event.x) != "#1":
            return None
        iid = a.identify_row(event.y)
        if not iid:
            return None
        e = self.journal[int(iid)]
        e.inclus = not e.inclus
        a.set(iid, "inclus", "☑" if e.inclus else "☐")
        return "break"

    def _inclure_tout(self, oui):
        for e in self.journal:
            e.inclus = oui
        self._rafraichir_journal()

    def deplacer_journal(self, sens):
        """Monte (sens = -1) ou descend (sens = 1) les résultats sélectionnés : l'ordre de la liste est celui du rapport PDF."""
        from tkinter import messagebox
        sel = sorted(int(i) for i in self.arbre_j.selection())
        if not sel:
            messagebox.showinfo(TITRE, "Sélectionner d'abord un ou plusieurs résultats dans la liste.")
            return
        n = len(self.journal)
        if sens < 0:
            if sel[0] == 0:
                return
            for k in sel:
                self.journal[k - 1], self.journal[k] = self.journal[k], self.journal[k - 1]
            nouveaux = [k - 1 for k in sel]
        else:
            if sel[-1] == n - 1:
                return
            for k in reversed(sel):
                self.journal[k + 1], self.journal[k] = self.journal[k], self.journal[k + 1]
            nouveaux = [k + 1 for k in sel]
        self._rafraichir_journal(nouveaux)

    def _entree_choisie(self):
        from tkinter import messagebox
        sel = self.arbre_j.selection()
        if not sel:
            messagebox.showinfo(TITRE, "Sélectionner un résultat dans la liste.")
            return None
        return int(sel[0])

    def basculer(self):
        i = self._entree_choisie()
        if i is not None:
            self.journal[i].inclus = not self.journal[i].inclus
            self._rafraichir_journal()
            self.arbre_j.selection_set(str(i))

    def revoir(self):
        i = self._entree_choisie()
        if i is None:
            return
        e = self.journal[i]
        win = self.tk.Toplevel(self.root)
        win.title(f"{TITRE} — {e.res.titre}")
        win.geometry("1100x680")
        z = ZoneResultat(win, self, e.famille, "revue")
        z.frame.pack(fill="both", expand=True, padx=6, pady=6)
        z.afficher(e.res)

    def supprimer_entree(self):
        """Retire du rapport tous les résultats sélectionnés."""
        if self._entree_choisie() is None:
            return
        for i in sorted((int(k) for k in self.arbre_j.selection()), reverse=True):
            del self.journal[i]
        self._rafraichir_journal()

    def vider_journal(self):
        if self.journal and boite_dialogue(self.root, TITRE, "Supprimer tous les résultats du rapport ?", ("Supprimer", "Annuler"), defaut=1) == 0:
            self.journal.clear()
            self._rafraichir_journal()

    def _meta_rapport(self):
        return {"titre": self.v_rap_titre.get().strip(), "auteur": self.v_rap_auteur.get().strip(), "conclusion": self.txt_rap.get("1.0", "end").strip()}

    def _fixer_meta_rapport(self, meta):
        self.v_rap_titre.set(meta.get("rapport_titre") or "Rapport — plans d'expériences")
        self.v_rap_auteur.set(meta.get("rapport_auteur") or "")
        self.txt_rap.delete("1.0", "end")
        self.txt_rap.insert("1.0", meta.get("rapport_conclusion") or "")

    def exporter_rapport(self):
        from tkinter import messagebox
        inclus = [e for e in self.journal if e.inclus]
        plans = [(c, f.plan) for c, f in self.familles.items() if f.plan is not None]
        if not inclus and not plans:
            messagebox.showinfo(TITRE, "Rien à inclure dans le rapport.")
            return
        ok, msg = verifier_reportlab()
        if not ok:
            messagebox.showerror(TITRE, msg)
            return
        chemin = choisir_fichier_ecriture(self.root, title="Exporter le rapport PDF", defaultextension=".pdf", filetypes=[("PDF", "*.pdf")],
                                          initialdir=str(Path.home()), initialfile=f"Rapport_DOE_{datetime.date.today():%Y%m%d}.pdf")
        if not chemin:
            return
        entrees = [(e.famille.cle, e.heure, e.res) for e in inclus]
        self.statut("Création du rapport PDF…")
        try:
            generer_pdf(chemin, lambda c: FAMILLES[c]["titre"][3:], plans, entrees, self._meta_rapport())
        except Exception as e:
            messagebox.showerror(TITRE, f"Rapport impossible : {type(e).__name__} : {e}")
            return
        self.statut(f"Rapport exporté : {Path(chemin).name}")
        if boite_dialogue(self.root, TITRE, "Rapport enregistré", ("Ouvrir", "Fermer"), defaut=0,
                          details=[("Dossier", str(Path(chemin).parent)), ("Fichier", Path(chemin).name)]) == 0:
            try:
                ouvrir_fichier(chemin)
            except Exception:
                messagebox.showinfo(TITRE, "Ouverture automatique impossible : ouvrir le PDF depuis le gestionnaire de fichiers.")

    # ------------------------------------------------------------------ projet
    def _entrees(self):
        return [(e.famille.cle, e.heure, e.res, e.inclus) for e in self.journal]

    def enregistrer(self):
        from tkinter import messagebox
        plans = {c: f.plan for c, f in self.familles.items() if f.plan is not None}
        if not plans and not self.journal:
            messagebox.showinfo(TITRE, "Rien à enregistrer.")
            return
        chemin = choisir_fichier_ecriture(self.root, title="Enregistrer le projet", defaultextension=EXT_PROJET,
                                          filetypes=[("Projet DOE", "*" + EXT_PROJET)], initialdir=str(Path.home()),
                                          initialfile=(Path(self.chemin_projet).stem if self.chemin_projet else "projet") + EXT_PROJET)
        if not chemin:
            return
        try:
            enregistrer_projet(chemin, plans, self._entrees(), {"alpha": self.v_alpha.get(), "rapport_titre": self.v_rap_titre.get(),
                                                                "rapport_auteur": self.v_rap_auteur.get(), "rapport_conclusion": self.txt_rap.get("1.0", "end").strip()})
        except Exception as e:
            messagebox.showerror(TITRE, f"Enregistrement impossible : {e}")
            return
        self.chemin_projet = chemin
        self._empreinte_enreg = self._empreinte()
        self.statut(f"Projet enregistré : {Path(chemin).name}")

    def ouvrir(self):
        from tkinter import filedialog, messagebox
        chemin = filedialog.askopenfilename(parent=self.root, title="Ouvrir un projet", filetypes=[("Projet DOE", f"*{EXT_PROJET} *{EXT_PROJET_ANCIEN}"), ("Tous les fichiers", "*.*")])
        if not chemin:
            return
        try:
            meta, plans, entrees = lire_projet(chemin)
        except ErreurDOE as e:
            messagebox.showerror(TITRE, str(e))
            return
        self._vider_tout()
        if meta.get("alpha"):
            self.v_alpha.set(str(meta["alpha"]))
        self._fixer_meta_rapport(meta)
        for cle, plan in plans.items():
            if cle in self.familles:
                self.familles[cle].restaurer(plan)
        for cle, heure, res, inclus in entrees:
            if cle in self.familles:
                fam = self.familles[cle]
                nom_zone = getattr(res, "zone_nom", "") or res.commande
                zone = self.page_mc.zone if nom_zone == "montecarlo" or res.commande in ("montecarlo", "robuste", "tolerance") else fam.zones.get(nom_zone)
                self.journal.append(EntreeJournal(fam, zone, res, heure, inclus))
                if zone is not None:                  # le dernier résultat de chaque sous-onglet y est réaffiché
                    zone.afficher(res)
                    if res.optimum and zone is self.page_mc.zone:
                        self.page_mc.dernier_optimum = res.optimum
                    elif res.optimum:
                        fam.dernier_optimum = res.optimum
        self._rafraichir_journal()
        self.chemin_projet = chemin
        self._empreinte_enreg = self._empreinte()
        self.statut(f"Projet ouvert : {Path(chemin).name}")

    def _vider_tout(self):
        for f in self.familles.values():
            f.plan = None
            f.reinitialiser_formulaire()                       # facteurs, interactions et options remis à leurs valeurs initiales
            f.dernier_optimum = None
            f.afficher_plan()
            f.maj_formulaires()
        self.v_alpha.set("0,05")
        self.journal.clear()
        self._rafraichir_journal()
        self._fixer_meta_rapport({})
        self.page_mc.reinitialiser()

    def effacer_onglet(self):
        """Efface les données de l'onglet affiché : plan (facteurs, options, réponses, résultats), simulation Monte-Carlo ou rapport."""
        courant = self.nb.select()
        for cle, cadre in self.cadres.items():
            if courant == str(cadre):
                self.familles[cle].effacer_plan(confirmer=True, avec_resultats=True)
                return
        if courant == str(self.cadre_mc):
            if boite_dialogue(self.root, TITRE, "Effacer les réglages et les résultats de la simulation Monte-Carlo ?", ("Effacer", "Annuler"), defaut=1) != 0:
                return
            self.journal[:] = [e for e in self.journal if e.zone is not self.page_mc.zone]
            self._rafraichir_journal()
            self.page_mc.reinitialiser()
            self.statut("Onglet Monte-Carlo effacé.")
        elif courant == str(self.cadre_rapport):
            if boite_dialogue(self.root, TITRE, "Effacer le rapport (titre, auteur, conclusions et liste des résultats) ?", ("Effacer", "Annuler"), defaut=1) != 0:
                return
            self.journal.clear()
            self._rafraichir_journal()
            self._fixer_meta_rapport({})
            self.statut("Rapport effacé.")
        else:
            from tkinter import messagebox
            messagebox.showinfo(TITRE, "Il n'y a rien à effacer dans cet onglet.")

    def nouveau(self):
        if (any(f.plan is not None for f in self.familles.values()) or self.journal) and \
                boite_dialogue(self.root, TITRE, "Abandonner le travail en cours et commencer un nouveau projet ?", ("Nouveau projet", "Annuler"), defaut=1) != 0:
            return
        self._vider_tout()
        self.chemin_projet = None
        self._empreinte_enreg = self._empreinte()
        self.statut("Nouveau projet.")

    def _empreinte(self):
        """Résumé de l'état du travail (plans, réponses, résultats du rapport, textes) : sert à savoir s'il a changé depuis le dernier enregistrement."""
        try:
            etat = {"plans": {c: f.plan.vers_dict() for c, f in self.familles.items() if f.plan is not None},
                    "journal": [(e.famille.cle, str(e.heure), bool(e.inclus), e.res.titre, len(e.res.brut or "") if isinstance(e.res.brut, str) else 0) for e in self.journal],
                    "meta": [self.v_alpha.get(), self.v_rap_titre.get(), self.v_rap_auteur.get(), self.txt_rap.get("1.0", "end").strip()]}
            return json.dumps(etat, sort_keys=True, default=str)
        except Exception:
            return None

    def quitter(self):
        if any(f.plan is not None for f in self.familles.values()) or self.journal:
            emp = self._empreinte()
            if emp is None or emp != self._empreinte_enreg:
                rep = boite_dialogue(self.root, TITRE, "Le travail en cours n'a pas été enregistré depuis sa dernière modification.\n\nQue faire ?",
                                     ("Enregistrer puis quitter", "Quitter sans enregistrer", "Annuler"), defaut=0)
                if rep == 0:
                    self.enregistrer()
                    if self._empreinte() != self._empreinte_enreg:      # enregistrement annulé ou en échec
                        return
                elif rep != 1:
                    return
        self.root.destroy()


def main():
    try:
        import tkinter  # noqa: F401
    except ImportError:
        sys.exit("Tkinter est absent : " + ("réinstaller Python en cochant « tcl/tk and IDLE »." if EST_WINDOWS else "sudo apt install -y python3-tk"))
    try:
        app = Application()
    except Exception as e:
        print(f"Impossible de démarrer l'interface : {e}", file=sys.stderr)
        raise
    app.root.mainloop()


if __name__ == "__main__":
    main()

