# Meca-Sol-Genius
Une Web app qui permet de comprendre la mécanique des sols avec le maximum de paramétres, il y'a l'intégration de labos et d'essai pour être prêt à tous les éventualités

## Ce qu'il y a dedans
- 7 chapitres de cours, exercices corrigés, cartes, défis, carnet d'erreurs, examen blanc, formulaire
- 18 essais de laboratoire et des labos à paramètres
- 7 fiches de révision, une par chapitre : définitions, formules, méthode, pièges, exemple, questions. Deux pages en PDF
- 18 fiches d'essai en PDF
- « Retenir cette partie », à la fin de chaque partie du cours : lecture, texte à trous, premières lettres, puis restitution sur feuille

L'app s'ouvre aussi sans réseau après une première visite. Un PDF reste disponible sans réseau une fois qu'il a été téléchargé. La progression est enregistrée dans le navigateur de chaque appareil.

## Organisation du dépôt
| Emplacement | Contenu |
|---|---|
| `index.html`, `sw.js` | le site, produit par `source/build.py` : ne pas modifier à la main |
| `img/`, `pdf/`, `icones/` | images des cours, PDF, icônes |
| `source/app.js` | le programme |
| `source/data.json` | le contenu : cours, exercices, essais |
| `source/style.css` | l'apparence |
| `source/textures/`, `source/polices/` | matières de sol et polices |
| `source/fiches/` | les fiches de révision : un texte `chN.txt` par chapitre, les dessins dans `figures.py` |
| `source/pdf/` | fabrication des PDF des essais |

## Modifier le site
Il faut Python 3, sans rien installer d'autre.

```
python3 source/build.py             # refait index.html et sw.js
python3 source/build.py hors-ligne  # un seul fichier, PDF compris : hors-ligne/mecasol.html
```

Pour regarder le résultat avant de l'envoyer : `python3 -m http.server`, puis ouvrir http://localhost:8000.

### Choisir ce qu'il faut retenir
Dans le cours (`source/data.json`), trois repères commandent les blocs « Retenir cette partie » :
- `data-m="titre du point"` sur un encadré, une liste, un tableau ou un paragraphe : il entre dans l'essentiel à retenir ;
- `<div class="mem" id="ch1-m1" data-t="titre de la partie"></div>` : fin d'une partie, c'est là que le bloc s'affiche ;
- `<span class="nt">…</span>` : remarque sur les documents, laissée de côté pendant la mémorisation.

## Changer une fiche de révision
Modifie `source/fiches/chN.txt` (une ligne par définition, formule, étape…), puis :

```
python3 source/fiches/fiches.py
python3 source/fiches/pdf.py        # il faut Chrome, Playwright et pikepdf
python3 source/build.py
```

## Refaire les PDF des essais
Seulement si le contenu des essais change. Il faut Chrome et les bibliothèques Python importées en tête des scripts.

```
python3 source/pdf/1_fiches.py
python3 source/pdf/2_pages.py
python3 source/pdf/3_alleger.py
python3 source/build.py
```
