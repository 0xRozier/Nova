# SN68 Miner — Déploiement sur Lium (2×RTX 4090)

Guide de déploiement du mineur nanobody sur une machine GPU louée via Lium.

## Pré-requis

- Compte Lium avec solde (20$ minimum pour ~22h)
- CLI Lium configuré (`lium init`)
- Wallet Bittensor avec un hotkey enregistré sur le subnet 68
- Repo de soumissions GitHub (privé, initialisé avec au moins un commit)
- GitHub Personal Access Token (fine-grained) avec accès Contents R/W sur le repo de soumissions

## 1. Provisionner la machine

```bash
# Lister les 2×RTX4090 disponibles, triées par prix
lium ls --gpu RTX4090 --count 2 --sort price_gpu

# Lancer le pod (22h de TTL = budget ~20$)
lium up <index> --name sn68-miner --ttl 22h -y

# Vérifier
lium ps
lium exec sn68-miner "nvidia-smi --query-gpu=name,memory.total --format=csv"
```

## 2. Cloner les repos

```bash
lium exec sn68-miner "cd /root && git clone --recurse-submodules https://github.com/metanova-labs/nova.git nova-upstream"
lium exec sn68-miner "cd /root && git clone https://github.com/0xRozier/Nova.git nova-lab"
# Passer sur la branche avec le code archive-edit
lium exec sn68-miner "cd /root/nova-lab && git checkout claude/eloquent-feynman-ipdup2"
```

## 3. Installer les dépendances (upstream)

```bash
lium exec sn68-miner "cd /root/nova-upstream && bash install_deps.sh"
```

Cela installe : uv, Rust, CUDA PyTorch, Boltz-2, BoltzGen, timelock (WASM),
RDKit, bittensor, les poids NanoBodyBuilder2 et Boltz-2, Aggrescan3D, HMMER,
MMseqs2, IgBLAST, et la base combinatoire (~120 MB).

**ATTENTION** : `lium exec` buffer la sortie — rien ne s'affiche pendant
l'install. Vérifier la progression via une session parallèle :
`lium exec sn68-miner "ps aux | grep install_deps | grep -v grep"`

Vérification :
```bash
lium exec sn68-miner "cd /root/nova-upstream && source .venv/bin/activate && python3 -c 'import torch; print(torch.cuda.device_count(), torch.cuda.get_device_name(0))'"
# Doit afficher: 2 NVIDIA GeForce RTX 4090
```

## 3b. Corrections post-install (obligatoires)

`install_deps.sh` ne couvre pas tout. Ces corrections sont nécessaires :

```bash
# 1. Compiler mkdssp 3.x (le 4.x du système ne lit pas les PDB de NanoBodyBuilder2)
lium exec sn68-miner "
  apt-get install -y libboost-all-dev autoconf automake libtool
  cd /tmp && git clone https://github.com/cmbi/dssp.git dssp3
  cd dssp3 && git checkout 3.1.4 && ./autogen.sh && ./configure
  sed -i 's/-Werror//g' Makefile && make -j\$(nproc)
  cp mkdssp /root/nova-upstream/.venv/bin/mkdssp
"

# 2. Créer le symlink dssp -> mkdssp 3.x (Biopython cherche 'dssp', pas 'mkdssp')
lium exec sn68-miner "ln -sf /root/nova-upstream/.venv/bin/mkdssp /root/nova-upstream/.venv/bin/dssp"

# 3. Patcher process_pdb.py de TNP (fix DSSP line length)
lium exec sn68-miner "cp /root/nova-upstream/NOVA-nanobody-filter/install/patches/TNP/process_pdb.py /root/nova-upstream/.venv/lib/python3.12/site-packages/scripts/process_pdb.py"

# 4. Installer aggrescan3d-rs et freesasa
lium exec sn68-miner "cd /root/nova-upstream/NOVA-nanobody-filter && bash install/install-aggrescan3d.sh"
```

## 4. Installer les dépendances (lab)

```bash
lium exec sn68-miner "source /root/nova-upstream/.venv/bin/activate && cd /root/nova-lab && uv pip install -r requirements.txt"
```

## 5. Transférer le hotkey (pas le coldkey)

```bash
lium exec sn68-miner "mkdir -p /root/.bittensor/wallets/Main/hotkeys"
# Copier le contenu du fichier hotkey local :
cat ~/.bittensor/wallets/Main/hotkeys/sub68
# Puis sur le pod :
lium exec sn68-miner "cat > /root/.bittensor/wallets/Main/hotkeys/sub68 << 'EOF'
{...contenu du hotkey...}
EOF"
```

## 6. Configurer le .env

```bash
lium exec sn68-miner "cat > /root/nova-upstream/.env << 'ENV_EOF'
SUBTENSOR_NETWORK=\"wss://entrypoint-finney.opentensor.ai:443\"
BT_NO_PARSE_CLI_ARGS=false
NOVA_SKIP_HISTORICAL_CHECKS=0

# GPU settings pour 2×RTX4090
NOVA_BOLTZ_SHARDS=4
NOVA_BOLTZ_GPUS=0,1,0,1
NOVA_BOLTZGEN_GPUS=0,1
NOVA_BOLTZ_THREADS=1
NOVA_MAX_CONCURRENT_TNP=8

# GitHub
GITHUB_TOKEN=\"<ton_token>\"
GITHUB_REPO_NAME=\"sn68-submissions\"
GITHUB_REPO_BRANCH=\"main\"
GITHUB_REPO_OWNER=\"0xRozier\"
GITHUB_REPO_PATH=\"\"

# Wallet
BT_WALLET_NAME=\"Main\"
BT_WALLET_HOTKEY=\"sub68\"
AUTO_UPDATE=\"0\"

# Chemins outils (obligatoires, install_deps ne les met pas dans le PATH)
NOVA_TNP=\"/root/nova-upstream/.venv/bin/TNP\"
NOVA_NANOFILTER=\"/root/nova-upstream/NOVA-nanobody-filter\"
NOVA_DSSP=\"/root/nova-upstream/.venv/bin/mkdssp\"
ENV_EOF"
```

## 7. Liens et données

```bash
# Lier la base combinatoire pour le lab
lium exec sn68-miner "mkdir -p /root/nova-lab/data && ln -sf /root/nova-upstream/combinatorial_db/molecules.sqlite /root/nova-lab/data/molecules.sqlite"

# Installer le dataset P05231 pré-construit (pas besoin de --build)
lium exec sn68-miner "source /root/nova-upstream/.venv/bin/activate && cd /root/nova-lab && python3 -m scripts.bootstrap --install-prebuilt --target P05231"
```

## 8. Construire le dataset et le modèle

```bash
# Dataset nanobody (utilise HMMER, disponible après install_deps)
lium exec sn68-miner "cd /root/nova-lab && source /root/nova-upstream/.venv/bin/activate && set -a && source /root/nova-upstream/.env && set +a && python3 -m scripts.build_nanobody_dataset"

# Surrogate model (CPU-bound)
lium exec sn68-miner "cd /root/nova-lab && source /root/nova-upstream/.venv/bin/activate && set -a && source /root/nova-upstream/.env && set +a && python3 -m scripts.train_nanobody_surrogate"
```

Note : le surrogate est optionnel pour la stratégie `archive_edit` qui
utilise `skip_surrogate=True`.

## 8b. Vérification du toolchain

```bash
lium exec sn68-miner "source /root/nova-upstream/.venv/bin/activate && cd /root/nova-lab && set -a && source /root/nova-upstream/.env && set +a && python3 -m scripts.doctor --quick"
```

Les checks critiques (11/14 minimum) :
- hmmscan, IMGT numbering, TNP, NanoBodyBuilder2, TNP process_pdb patch,
  ImmuneBuilder refine.py, mkdssp (doit afficher 3.x, pas 4.x),
  aggrescan3d-rs, freesasa

Les FAIL acceptables : training dataset, surrogate model, design_iiptm
surrogate (optionnels avec `archive_edit`).

## 9. Créer le script de lancement

```bash
lium exec sn68-miner "cat > /root/run_mine.sh << 'SCRIPT'
#!/bin/bash
cd /root/nova-lab
source /root/nova-upstream/.venv/bin/activate
set -a; source /root/nova-upstream/.env; set +a
export PYTHONUNBUFFERED=1
python3 -m scripts.mine --wallet Main --hotkey sub68 --nova-dir /root/nova-upstream --strategy archive_edit \"\$@\" >> /root/mine.log 2>&1
SCRIPT
chmod +x /root/run_mine.sh"
```

## 10. Dry run

```bash
lium exec sn68-miner "rm -f /root/mine.log && bash /root/run_mine.sh --once"
# lium exec buffer la sortie ; vérifier le log via une autre session :
lium exec sn68-miner "tail -20 /root/mine.log"
# Doit se terminer par "dry run: nothing committed on chain"
```

## 11. Lancement live (avec tmux)

**Important** : `lium exec` ne persiste pas les processus après déconnexion.
Utiliser tmux :

```bash
lium exec sn68-miner "rm -f /root/mine.log && tmux new-session -d -s miner 'bash /root/run_mine.sh --live'"
```

Surveiller :
```bash
lium exec sn68-miner "tail -20 /root/mine.log"
lium exec sn68-miner "cat /root/nova-lab/data/mining/journal.jsonl"
# Arrêter :
lium exec sn68-miner "tmux kill-session -t miner"
```

## Coûts

| Configuration | $/h | $/jour | Budget 20$ |
|---|---|---|---|
| 2×RTX 4090 | ~0.90 | ~21.6 | ~22h |

Seuil de rentabilité : 0.3% de taux de victoire (~1 victoire tous les 3 jours).

## Dépannage

- **`FileNotFoundError: ...nanobodies.parquet`** : lancer `scripts.build_nanobody_dataset`
- **`FileNotFoundError: ...surrogate.joblib`** : lancer `scripts.train_nanobody_surrogate`
- **`bt.wallet` / `bt.subtensor` AttributeError** : bittensor v10 utilise `bt.Wallet` / `bt.Subtensor` (capitalisé) — le code gère ça avec `getattr(bt, "Wallet", None) or bt.wallet`
- **lium exec & background** : `lium exec` ne supporte pas `&` ni `nohup` ; utiliser `tmux new-session -d -s <name> '<cmd>'`
- **lium exec buffer** : la sortie n'apparaît qu'à la fin de la commande ; vérifier la progression via `lium exec sn68-miner "ps aux | grep <pattern> | grep -v grep"`
- **Config drift** : `python3 -m scripts.doctor --quick` avant chaque session GPU

## Pièges rencontrés (décembre 2026)

Ces problèmes ont coûté du temps lors du premier déploiement réussi :

1. **mkdssp 4.x incompatible** : Ubuntu 24.04 installe dssp 4.2.2 par défaut.
   mkdssp 4.x ne lit pas les PDB de NanoBodyBuilder2 (lignes 79 chars au lieu
   de 80). Il faut compiler mkdssp 3.x depuis cmbi/dssp (tag 3.1.4) et
   remplacer le binaire système. Sans ça, DSSP échoue sur 100% des séquences
   et PSH n'est pas mesuré correctement.

2. **Symlink dssp obligatoire** : Biopython appelle l'exécutable `dssp`, pas
   `mkdssp`. Même après avoir installé mkdssp 3.x dans le venv, il faut
   créer `ln -sf .../mkdssp .../dssp` sinon Biopython trouve /usr/bin/dssp
   (4.x) et échoue silencieusement.

3. **NOVA_TNP, NOVA_NANOFILTER, NOVA_DSSP** : ces variables d'env ne sont
   définies nulle part par `install_deps.sh`. Sans elles, TNP n'est pas trouvé
   (`/home/user/venv-tnp/bin/TNP` n'existe pas sur un pod), aggrescan3d-rs
   n'est pas trouvé, et le PSH screen est sauté.

4. **Archive uniqueness avec CDR3 courts** : l'archive-edit strategy avec
   CDR3 length ≤ 12 ne change pas assez de résidus pour passer sous 95%
   whole-sequence identity. La diversification CDR1/CDR2 (mutations ponctuelles)
   est nécessaire mais fait baisser la V identity — 1248/5000 candidats rejetés
   pour V identity < 82% lors du premier run. Il faudrait idéalement muter
   les CDR plutôt que les FR pour préserver la V identity.

5. **Pods fantômes** : vérifier `lium ps` avant de lancer un nouveau pod.
   Un pod sans TTL (`removal_scheduled_at: null`) brûle du crédit indéfiniment.
   Supprimer avec `lium rm <name>`.
