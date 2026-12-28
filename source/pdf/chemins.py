"""Chemins communs à la fabrication des PDF. Les fichiers de travail vont dans source/pdf/_travail (non versionné)."""
import os, re, base64
ICI = os.path.dirname(os.path.abspath(__file__)) + '/'
S = os.path.dirname(ICI[:-1]) + '/'
R = os.path.dirname(S[:-1]) + '/'
TRAV = ICI + '_travail/'
for d in ('docs', 'img'): os.makedirs(TRAV + d, exist_ok=True)
POLICES = S + 'polices/'
KCSS = '<style>' + open(S + 'katex.css', encoding='utf8').read() + '</style>'
KJS = '<script>' + open(S + 'katex.js', encoding='utf8').read() + '</script>'
class Images(dict):
    def __missing__(self, k): return 'data:image/webp;base64,' + base64.b64encode(open(R + f'img/{k}.webp', 'rb').read()).decode()
IMG = Images()
