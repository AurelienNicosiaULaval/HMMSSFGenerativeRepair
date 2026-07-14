# Guide de relecture du manuscrit

Ce dépôt contient un prototype méthodologique, le manuscrit associé et les
éléments reproductibles qui alimentent les résultats actuellement intégrés au
papier.

## Ordre de lecture conseillé

1. `article/build/main.pdf` pour lire la version rendue.
2. `article/main.tex` pour modifier directement le manuscrit.
3. `analysis/simulation_study/README.md` pour comprendre le statut exact des
   simulations.
4. `analysis/simulation_study/scenario_designs.R` et
   `analysis/simulation_study/run_scenarios.R` pour examiner la construction des
   scénarios.
5. `R/diagnose_hmmssf.R`, `R/diagnostics_state.R` et
   `R/simulate_hmmssf.R` pour examiner le coeur méthodologique.

## État vérifié au 14 juillet 2026

- Le manuscrit compile en 25 pages, sans citation ni référence LaTeX non
  résolue.
- Les tests unitaires du paquet réussissent.
- La validation structurelle des scénarios S0 à S8 réussit.
- Le pipeline complet en mode `smoke` réussit.
- Les résultats intégrés au manuscrit correspondent à une exécution réduite de
  25 réplications, 49 simulations Monte Carlo par diagnostic et 350 positions
  par trajectoire.
- Le scénario S6 sur les barrières n'a pas été exécuté.
- Les scénarios de simulation intégrés évaluent des structures candidates
  contrôlées. Ils ne réestiment pas un HMM-SSF à chaque réplication.
- L'interface de simulation directe est complète pour les listes génériques
  contenant des noyaux explicites. La reconstruction automatique de noyaux
  génératifs à partir d'un objet ajusté par `hmmSSF` n'est pas implémentée.
- L'exemple zèbre repose sur des ajustements `hmmSSF` et 99 simulations Markov
  par modèle. Les ajustements multi-états ont un code de convergence égal à 1;
  l'exemple doit donc rester présenté comme un écran diagnostique.

## Portée actuelle du manuscrit

La version courante est volontairement un brouillon technique. Elle contient
le cadre méthodologique, les diagnostics, le plan de simulation, les résultats
préliminaires intégrés et l'exemple zèbre. Elle ne contient pas encore de
résumé, d'introduction générale, de discussion complète ni de conclusion.

Les priorités de relecture sont les suivantes:

1. vérifier le positionnement scientifique et la terminologie HMM-SSF;
2. décider si l'étude finale doit rester conditionnelle à des paramètres connus
   ou inclure une réestimation complète à chaque réplication;
3. revoir l'interprétation des fréquences de rejet, actuellement calculées par
   ligne diagnostique et donc pondérées par le nombre d'états;
4. décider du statut de la stratégie Viterbi-tube, qui est une sensibilité par
   score et non un échantillonnage postérieur conditionnel exact;
5. compléter la structure éditoriale et la liste finale des auteurs et
   affiliations.

## Modifier le papier

Les modifications de texte doivent être faites dans `article/main.tex`. Les
fichiers sous `article/generated/` sont produits par les scripts et ne doivent
pas être modifiés manuellement. Les figures de simulation sont sous
`article/figures/simulation/`.

Pour recompiler localement:

```sh
cd article
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build main.tex
```

Pour régénérer les tableaux et figures à partir des résultats CSV déjà suivis:

```sh
Rscript analysis/simulation_study/render_existing_results.R
```

Les commentaires de relecture peuvent être ajoutés directement dans le fichier
LaTeX ou dans un fichier Markdown séparé. Les commentaires de l'interface
Overleaf ne sont pas inclus dans la synchronisation Git.

## Visibilité du dépôt

Au moment de la vérification du 14 juillet 2026, le dépôt GitHub et son site
GitHub Pages étaient publics. Une relecture confidentielle exige donc de rendre
le dépôt privé et de désactiver ou remplacer le site public avant l'envoi du
lien de collaboration.
