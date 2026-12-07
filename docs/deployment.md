# Deployment

## Local development

```bash
git clone https://github.com/lcerdeira/plasmidnet.git
cd plasmidnet
pip install -r requirements.txt
python build_db.py       # downloads the PLSDB tables from Figshare, builds data/plsdb.db
python import_pling.py   # adds the pling clusters (3 MB from Zenodo)
python app.py            # http://localhost:8050
```

The app pre-computes its charts when it starts, so the first page takes a few
minutes to answer.

### Requirements

- Python 3.9 or later
- NCBI BLAST+ (`blastn`) for **Viewer → Compare**: `brew install blast` or
  `apt install ncbi-blast+`. Without it the comparison page says so and shows
  the gene maps without homology.
- About 500 MB of disk for the database

### Environment variables

| Variable | Purpose |
|----------|---------|
| `PORT` | Port of the development server (default 8050) |
| `BLASTN_PATH` | Location of `blastn` when it is not on `PATH` |
| `NCBI_API_KEY` | Optional. Raises the NCBI rate limit for the viewer and the sync |

## Production: one Linux host with systemd

[plasmidnet.org](https://plasmidnet.org) runs on a single small server: gunicorn
as a systemd service, behind nginx with a Let's Encrypt certificate. The unit
files and the step-by-step notes are in the
[`deploy/`](https://github.com/lcerdeira/plasmidnet/tree/main/deploy) folder of
the repository.

### Always on

```bash
sudo cp deploy/plasmidnet.service /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now plasmidnet
```

`Restart=always` brings the app back if it stops and `enable` starts it at
boot. gunicorn listens on `127.0.0.1:8050` only; nginx is the public entry
point, so port 8050 does not need to be open in the firewall.

The service uses **one gunicorn worker** (with threads). Finished comparisons
are kept in the memory of that worker so that the circular plot can be redrawn
and the sequences downloaded; with several workers those requests could reach a
worker that does not hold the result.

### Sync with NCBI

```bash
sudo cp deploy/plasmidnet-sync.service deploy/plasmidnet-sync.timer /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now plasmidnet-sync.timer
```

Every 6 hours `sync_ncbi.py` adds the complete plasmids that NCBI released or
changed since the last run. See [Keeping up with NCBI](database.md#keeping-up-with-ncbi).

### Updating the code

```bash
cd ~/plasmidnet
git pull
python3 -m pip install --user -r requirements.txt
sudo systemctl restart plasmidnet
```

### nginx

A minimal server block; certbot adds the TLS lines.

```nginx
server {
    server_name plasmidnet.org;
    location / {
        proxy_pass http://127.0.0.1:8050;
        proxy_set_header Host $host;
        proxy_set_header X-Forwarded-Proto $scheme;
        proxy_read_timeout 300s;   # a comparison of ten large plasmids takes a while
    }
}
```

**Compression.** The charts travel as JSON and nginx does not compress by
default. `deploy/nginx-compression.conf` turns gzip on for the scripts, the
styles and the JSON:

```bash
sudo cp deploy/nginx-compression.conf /etc/nginx/conf.d/compression.conf
sudo nginx -t && sudo systemctl reload nginx
```

**No visitor logs.** PlasmidNet keeps no record of who visits. gunicorn writes
no access log, and nginx is told not to write one with `access_log off;` in the
`http` block of `/etc/nginx/nginx.conf`. The error log stays on; it records
failed requests only.

### What makes a tab fast

- The heavy charts (models, maps, co-occurrence) are computed once, when the
  app starts. That is why a restart takes one to two minutes.
- Each tab is then built once and kept in memory as plain data. A visit sends
  that copy; nothing is queried or drawn again.
- The copy is dropped when the database file changes (a sync, an import), and
  the tab is built again on the next visit. The heavy charts of the first
  point still need a restart to take new data in.
- The Viewer and API tabs are built on every visit; they are small.

## Docker (optional)

```dockerfile
FROM python:3.12-slim
RUN apt-get update && apt-get install -y ncbi-blast+ && rm -rf /var/lib/apt/lists/*
WORKDIR /app
COPY requirements.txt .
RUN pip install -r requirements.txt
COPY . .
RUN python build_db.py && python import_pling.py
CMD gunicorn app:server --workers 1 --threads 4 --timeout 300 --bind 0.0.0.0:${PORT:-8050}
```

## Typing the NCBI plasmids (MOB-suite + AMRFinderPlus)

Plasmids that come from NCBI rather than PLSDB arrive with metadata only. Their
typing and resistance genes are computed offline, on a machine with enough
cores, and imported:

```bash
python import_mobsuite_results.py mob_results.csv amr_results.tsv
```

The `curation/` folder holds the pipeline that downloads the sequences, removes
duplicates between PLSDB and NCBI and prepares the inputs. See
[Curation pipeline](database.md#curation-pipeline).
