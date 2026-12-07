# Deploying PlasmidNet

PlasmidNet runs on one Linux host as a gunicorn service behind nginx. The
files here are for systemd; paths assume the code is in
`/home/ec2-user/plasmidnet` and runs with the system `python3`.

## Update the code

```bash
cd ~/plasmidnet
git pull
python3 -m pip install --user -r requirements.txt
sudo systemctl restart plasmidnet
```

The first time this version is installed, run these before the restart (each
is described below):

```bash
python3 import_pling.py                      # pling clusters
W=/tmp/plasmidnet_cur                        # count each plasmid once (3 commands)
python3 curation/01_download_plsdb.py --out-dir $W/01_plsdb --skip-fasta
python3 curation/00_accession_overlap_from_db.py --out-dir $W/00_db \
    --plsdb-nuccore-csv $W/01_plsdb/nuccore.csv --report $W/accession_overlap_report.md
python3 import_curation.py --overlap $W/00_db/db_records.tsv
python3 sync_ncbi.py --refresh-topology      # topology of the NCBI records, about 20 min
blastn -version                              # must work for Viewer > Compare
```

Back up `data/plsdb.db` first (`sqlite3 data/plsdb.db ".backup data/plsdb.backup.db"`).
The imports only add tables; `--refresh-topology` rewrites one column of
`ncbi_extra`, which earlier versions of the harvest filled with "linear" for
nearly every record.

The app pre-computes its charts at start-up, so it answers a few minutes
after a restart.

## Always on

```bash
sudo cp deploy/plasmidnet.service /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now plasmidnet
```

`Restart=always` brings the app back if it stops, and `enable` starts it at
boot. The unit binds gunicorn to `127.0.0.1`, so the app is reachable only
through nginx; port 8050 does not need to be open in the firewall.

## No visitor logs

PlasmidNet keeps no record of who visits. gunicorn writes no access log
unless asked to, and the unit here does not ask. nginx does log every request
with its IP address by default; turn that off in the `http` block of
`/etc/nginx/nginx.conf` (or in the server block of the site):

```nginx
access_log off;
```

```bash
sudo nginx -t && sudo systemctl reload nginx
sudo sh -c 'rm -f /var/log/nginx/access.log*'    # logs written so far
```

The error log stays on. It records failed requests only, but each entry
carries the client address, so let logrotate keep it for a short time.

## Compression

The charts travel as JSON and some tabs are large (Geography is close to 7 MB,
Analytics over 2 MB), so most of the waiting is download time, not computing.
nginx does not compress by default. Turn it on:

```bash
sudo cp deploy/nginx-compression.conf /etc/nginx/conf.d/compression.conf
sudo nginx -t && sudo systemctl reload nginx
curl -s -o /dev/null -D - -H 'Accept-Encoding: gzip' https://plasmidnet.org/_dash-layout | grep -i content-encoding
```

The last command prints `Content-Encoding: gzip` when it works. The reload does
not interrupt the site. Geography goes down to about 1 MB and Analytics to
about 0.6 MB.

## Sync with NCBI

`sync_ncbi.py` asks NCBI for complete plasmids added or changed since its last
run and inserts the ones PlasmidNet lacks into the `ncbi_extra` table. A
RefSeq record and its INSDC original (`NZ_CP000001.1` / `CP000001.1`) count
as one plasmid. Runs are recorded in the `sync_log` table.

```bash
sudo cp deploy/plasmidnet-sync.service deploy/plasmidnet-sync.timer /etc/systemd/system/
sudo systemctl daemon-reload
sudo systemctl enable --now plasmidnet-sync.timer
systemctl list-timers plasmidnet-sync.timer     # next run
python3 sync_ncbi.py --dry-run                  # what a run would add
```

The timer fires every 6 hours. The total in the page header, the "Synced
with NCBI" date and the Sequencing Platform chart are read from the database
on each visit, so new plasmids appear without a restart. The other charts are
computed at start-up: restart the service (for example weekly, at a quiet
hour) to bring them up to date.

A run that could not read every record NCBI announced is logged as failed
(`sync_log.status` holds the reason) and the next run covers the same days
again.

New plasmids arrive with NCBI metadata only. Replicon typing, resistance
genes and curation are added by the pipeline in `curation/`.

## BLAST+ (needed by Viewer > Compare)

The comparison runs `blastn`. Without it the page says so and shows the gene
maps without homology. Amazon Linux 2023 has no BLAST+ package; install the
NCBI build (282 MB download, about 90 MB kept):

```bash
cd /tmp
curl -LO https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ncbi-blast-2.17.0+-x64-linux.tar.gz
curl -LO https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/ncbi-blast-2.17.0+-x64-linux.tar.gz.md5
md5sum -c ncbi-blast-2.17.0+-x64-linux.tar.gz.md5
tar -xzf ncbi-blast-2.17.0+-x64-linux.tar.gz ncbi-blast-2.17.0+/bin/blastn ncbi-blast-2.17.0+/bin/makeblastdb
sudo install -m 755 ncbi-blast-2.17.0+/bin/blastn ncbi-blast-2.17.0+/bin/makeblastdb /usr/local/bin/
rm -rf ncbi-blast-2.17.0+ ncbi-blast-2.17.0+-x64-linux.tar.gz*
blastn -version
```

If `blastn` lives elsewhere, set `BLASTN_PATH` in the service environment.

## RefSeq/INSDC copies

About two thirds of the records harvested from NCBI are the INSDC or RefSeq
copy of a plasmid PlasmidNet already holds (`CP000001.1` and `NZ_CP000001.1`).
Flag them once after updating the code, so that each plasmid is counted once:

```bash
W=/tmp/plasmidnet_cur
python3 curation/01_download_plsdb.py --out-dir $W/01_plsdb --skip-fasta    # PLSDB record table, 17 MB
python3 curation/00_accession_overlap_from_db.py --out-dir $W/00_db \
    --plsdb-nuccore-csv $W/01_plsdb/nuccore.csv --report $W/accession_overlap_report.md
python3 import_curation.py --overlap $W/00_db/db_records.tsv
```

The PLSDB record table names the INSDC original of each `NC_` record; without
it (drop the first command and `--plsdb-nuccore-csv`) only the `NZ_` copies
are matched. Step 00 reads the database and takes a few seconds.

Some NCBI records carry a sequence that is already counted, of a PLSDB plasmid
or of another NCBI record, under an unrelated accession, which only a
comparison of the sequences shows. The curation pipeline lists them (step 07,
`07_containment/ncbi_vs_plsdb.tsv`, 11 MB); copy that file from the machine
that ran the pipeline and flag them too, so that no sequence is counted twice
between PLSDB and NCBI or within the NCBI records:

```bash
python3 import_curation.py --duplicates /tmp/plasmidnet_cur/ncbi_vs_plsdb.tsv
```

Run it after `--overlap`, and again whenever `--overlap` is run (that command
rebuilds the table and says so).

Nothing is deleted (`python3 import_curation.py --clear` restores the raw
counts). The banner picks up the new totals on the next page load. See
`curation/` for the full, sequence-based pipeline.

## Sequencing platform

The Sequencing Platform chart and the "Sequencing & assembly" block of the
Viewer read the `seq_platform` table. It is made from the GenBank header of
every record, which takes about an hour and a half of requests to NCBI (no
sequences, 0.2 GB of disk):

```bash
cd ~/plasmidnet/curation
WORKDIR=/tmp/plasmidnet_cur ./run_all.sh 00 02 08
cd ..
python3 import_curation.py --platform /tmp/plasmidnet_cur/08_platform/platform.tsv
```

The chart appears on the next visit; no restart is needed. The steps can be
run on another machine and `platform.tsv` copied over; the download can be
interrupted and resumed. Without the table the dashboard leaves the chart and
the block out.

## pling clusters

`import_pling.py` downloads the pling clustering of PLSDB from Zenodo
(doi:10.5281/zenodo.23336685, two files, 3 MB) into `data/raw/pling/` and
creates the `pling` table. Run it once after updating the code, and again
if the Zenodo record is updated (`python3 import_pling.py --force`).
