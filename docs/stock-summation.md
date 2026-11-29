# Sommation compensée du stock adulte

SEAPODYM additionne les contributions des mailles, des classes d’âge
adultes et des pas de temps retenus pour calculer la biomasse moyenne
qui alimente la pénalité de stock. Les petites contributions à une
somme déjà grande peuvent perdre des chiffres significatifs. La
méthode de Neumaier conserve une correction des arrondis dans une
seconde variable en double précision.

## Configuration dans un parfile

Placer l’élément directement sous `<par>`. Ne déclarer qu’une valeur.
Le réglage reste fixe pendant une évaluation ou une optimisation.

Mode de référence pour les nouveaux calculs

```xml
<stock_summation value="neumaier"/>
```

Reproduction de la sommation historique

```xml
<stock_summation value="simple"/>
```

En l’absence de l’élément, le programme utilise **Neumaier**. Pour
rejouer un ancien calcul avec un binaire récent, déclarer explicitement
`simple` ou réutiliser le binaire archivé. Le journal et les métadonnées
`--fd-point` indiquent le mode effectif. Une valeur inconnue arrête
l’initialisation.

## Portée de la correction

Le cumul est réinitialisé à chaque évaluation et conserve sa correction
entre les âges et les mois. Les contributions, leur ordre et les règles
de sélection restent ceux du modèle. Les versions avec et sans adjoint
partagent le même accumulateur.

Soient `S` le stock simulé, `S0` le seuil et `w` le poids de la
pénalité. Le coût de stock vaut `w * max(0, S - S0)^2 / 2`. Au-dessus du
seuil, son adjoint multiplie le gradient du stock par `w * (S - S0)`.
Le cumul corrigé améliore la valeur numérique de `S`. La dérivée
de la somme mathématique reste inchangée. Le calcul intervient en
simulation, en optimisation et dans les évaluations utilisées par
les diagnostics de dérivées lorsque la pénalité est active.

## Validation et limites

Sur le parent J28 du Pacifique Sud, les deux modes ont donné les mêmes
cartes et séries appariées à paramètres fixés. Sur JITTER_11, le cumul
corrigé a rapproché la courbure obtenue par différence de coûts de celle
obtenue par différence de gradients au pas interne de 10⁻⁷. Les deux
reprises courtes de J28 ont suivi une descente pratiquement identique
jusqu’au plafond de 24 évaluations. Ces résultats couvrent les cas
testés. Des chemins d’optimisation différents restent possibles si
le minimiseur est sensible aux derniers chiffres.

Cette option vise la pénalité de stock. Les sommes du coût total,
des fréquences de longueur et de l’adjoint lui-même gardent leurs
méthodes d’accumulation.
