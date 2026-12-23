# Documentation web de mdff

Pages en Markdown, mises en forme par Jekyll. GitHub Pages les construit
directement depuis ce dossier.

- `_data/keywords.yml` : tous les mots-clés du programme. L'en-tête du fichier
  explique les champs. **C'est le seul fichier à modifier pour ajouter ou corriger un
  mot-clé** : les pages, les liens et l'index suivent.
- `*.md` : textes des pages. `[[temp]]` y devient un lien vers le mot-clé `temp`.
- `_data/pages.yml` : menu.

Pour voir les pages en local :

    gem install jekyll kramdown-parser-gfm webrick
    jekyll serve --source docs

puis ouvrir http://localhost:4000/mdff/.
