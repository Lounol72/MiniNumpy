#!/usr/bin/env python3
"""Crée les sous-issues d'un epic à partir de sa section « ## Stories ».

Chaque ligne « - [ ] US-6.1 · Titre » de la section devient une issue :
label story, même milestone que l'epic, corps tiré du modèle User story,
attachée en sous-issue de l'epic. La ligne est ensuite réécrite en
« - [ ] #12 », donc relancer le script ne recrée rien.

Seule la section « ## Stories » est lue : les cases de « ## Fini quand »
ne sont pas des stories.

Variables d'environnement :
  GH_REPO   propriétaire/dépôt (fournie par l'Action)
  EPIC      numéro de l'issue epic
  DRY_RUN   si non vide : affiche ce qui serait fait, sans rien créer
"""

import json
import os
import re
import subprocess
import sys
from pathlib import Path

REPO = os.environ["GH_REPO"]
EPIC = os.environ["EPIC"]
DRY_RUN = bool(os.environ.get("DRY_RUN"))
MODELE = Path(__file__).resolve().parents[1] / "ISSUE_TEMPLATE" / "user-story.md"

# « - [ ] titre », mais pas « - [ ] #12 » (déjà créée) ni une case cochée
LIGNE_STORY = re.compile(r"^(\s*[-*] \[ \] )(?!#\d+\b)(\S.*?)\s*$")
# Ligne d'exemple du modèle laissée telle quelle : « US-N.1 · »
EXEMPLE = re.compile(r"^US-N\.\d*\s*·?\s*$")


def gh(*args: str) -> str:
    return subprocess.run(["gh", *args], check=True, capture_output=True, text=True).stdout


def corps_modele() -> str:
    """Le modèle User story sans son en-tête YAML."""
    texte = MODELE.read_text(encoding="utf-8")
    if texte.startswith("---"):
        texte = texte.split("---", 2)[2]
    return texte.strip()


def lignes_a_creer(corps: list[str]) -> list[tuple[int, str, str]]:
    """(indice de la ligne, préfixe « - [ ] », titre) dans la section Stories."""
    trouvees, dans_stories = [], False
    for i, ligne in enumerate(corps):
        if ligne.startswith("## "):
            dans_stories = ligne[3:].strip().lower() == "stories"
            continue
        if dans_stories and (m := LIGNE_STORY.match(ligne)) and not EXEMPLE.match(m.group(2)):
            trouvees.append((i, m.group(1), m.group(2)))
    return trouvees


def main() -> None:
    epic = json.loads(gh("api", f"repos/{REPO}/issues/{EPIC}"))
    corps = (epic.get("body") or "").replace("\r\n", "\n").split("\n")
    a_creer = lignes_a_creer(corps)
    if not a_creer:
        print(f"Epic #{EPIC} : aucune story à créer.")
        return

    milestone = (epic.get("milestone") or {}).get("title")
    # Garde-fou si une exécution précédente a créé l'issue sans réécrire l'epic
    existantes = {
        i["title"]: i["number"]
        for i in json.loads(gh("issue", "list", "--label", "story", "--state", "all",
                               "--limit", "500", "--json", "number,title"))
    }
    modele = corps_modele()

    for indice, prefixe, titre in a_creer:
        if titre in existantes:
            numero = existantes[titre]
            print(f"« {titre} » existe déjà : #{numero}")
        elif DRY_RUN:
            print(f"[essai] créerait « {titre} » (milestone : {milestone or 'aucun'})")
            continue
        else:
            args = ["issue", "create", "--title", titre, "--label", "story",
                    "--body", f"Epic : #{EPIC}\n\n{modele}"]
            if milestone:
                args += ["--milestone", milestone]
            numero = int(gh(*args).strip().rsplit("/", 1)[1])
            print(f"Créée : #{numero} « {titre} »")

        if DRY_RUN:
            continue
        # L'API veut l'id interne de l'issue, pas son numéro. Erreur 422 si
        # elle est déjà sous-issue de cet epic : on l'ignore.
        id_interne = gh("api", f"repos/{REPO}/issues/{numero}", "--jq", ".id").strip()
        attache = subprocess.run(
            ["gh", "api", "-X", "POST", f"repos/{REPO}/issues/{EPIC}/sub_issues",
             "-F", f"sub_issue_id={id_interne}"],
            capture_output=True, text=True)
        if attache.returncode != 0 and "422" not in attache.stderr:
            sys.exit(attache.stderr)
        corps[indice] = f"{prefixe}#{numero}"

    if not DRY_RUN:
        gh("issue", "edit", EPIC, "--body", "\n".join(corps))
        print(f"Epic #{EPIC} mis à jour.")


if __name__ == "__main__":
    main()
