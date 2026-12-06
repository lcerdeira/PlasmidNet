# REST API

PlasmidNet provides a REST API for programmatic access to the plasmid database. All endpoints return JSON.

**Base URL**: `https://plasmidnet.org/api/`

## Endpoints

### GET /api/

API documentation and endpoint list.

```bash
curl https://plasmidnet.org/api/
```

```json
{
  "name": "PlasmidNet API",
  "version": "1.0",
  "total_plasmids": 72556,
  "endpoints": {
    "/api/plasmid/<accession>": "Get plasmid details (nuccore + typing + AMR)",
    "/api/search?q=<query>": "Search plasmids by description, organism, or accession",
    "/api/amr?gene=<gene>": "Get plasmids carrying a specific AMR gene",
    "/api/amr/classes": "List all AMR drug classes with counts",
    "/api/typing?inc=<inc_group>": "Get plasmids by Inc group",
    "/api/typing/mobility": "Mobility distribution",
    "/api/taxonomy?genus=<genus>": "Get plasmids by genus",
    "/api/pling/<accession>": "pling community and subcommunity of a plasmid",
    "/api/pling?community=<n>&subcommunity=<m>": "Plasmids in a pling community or subcommunity",
    "/api/pling/stats": "pling clustering summary",
    "/api/stats": "Database summary statistics"
  }
}
```

`total_plasmids` counts the PLSDB plasmids, which carry full annotation.

### GET /api/plasmid/{accession}

Get full details for a single plasmid including nuccore, typing, and AMR data.

```bash
curl https://plasmidnet.org/api/plasmid/NZ_CP031107.1
```

**Response**: JSON with `nuccore`, `taxonomy`, `typing`, `amr`, `mob`, `pling` and `sequencing` fields. `pling` is `null` for plasmids without an assignment; `sequencing` (platform, technology as submitted, assembly method, coverage) is `null` when the platforms are not loaded.

### GET /api/search

Search plasmids by description, organism, or accession.

| Parameter | Type | Description |
|-----------|------|-------------|
| `q` | string | Search query (min 2 chars) |
| `limit` | int | Max results (default 100, max 500) |

```bash
# Search for KPC plasmids
curl "https://plasmidnet.org/api/search?q=KPC&limit=10"

# Search by organism
curl "https://plasmidnet.org/api/search?q=Klebsiella"
```

### GET /api/amr

Get plasmids carrying a specific AMR gene or drug class.

| Parameter | Type | Description |
|-----------|------|-------------|
| `gene` | string | AMR gene symbol (e.g., `blaTEM`, `sul1`) |
| `class` | string | Drug class (e.g., `BETA-LACTAM`, `MERCURY`) |
| `limit` | int | Max results (default 100) |

```bash
# Find plasmids with blaKPC
curl "https://plasmidnet.org/api/amr?gene=blaKPC"

# Find mercury resistance
curl "https://plasmidnet.org/api/amr?class=MERCURY"
```

### GET /api/amr/classes

List all AMR drug classes with plasmid counts.

```bash
curl https://plasmidnet.org/api/amr/classes
```

### GET /api/amr/genes

Top AMR genes with counts.

```bash
curl "https://plasmidnet.org/api/amr/genes?limit=10"
```

### GET /api/typing

Get plasmids by Inc group or mobility type.

| Parameter | Type | Description |
|-----------|------|-------------|
| `inc` | string | Inc group (e.g., `IncFIB`, `IncFII`) |
| `mobility` | string | `conjugative`, `mobilizable`, or `non-mobilizable` |
| `limit` | int | Max results (default 100) |

```bash
# Find IncFIB plasmids
curl "https://plasmidnet.org/api/typing?inc=IncFIB&limit=5"

# Find conjugative plasmids
curl "https://plasmidnet.org/api/typing?mobility=conjugative&limit=5"
```

### GET /api/typing/mobility

Get mobility distribution.

```bash
curl https://plasmidnet.org/api/typing/mobility
```

```json
{
  "conjugative": 22588,
  "mobilizable": 21152,
  "non-mobilizable": 28816
}
```

### GET /api/typing/inc

Top Inc groups with counts.

```bash
curl "https://plasmidnet.org/api/typing/inc?limit=10"
```

### GET /api/taxonomy

Get plasmids by genus or species.

| Parameter | Type | Description |
|-----------|------|-------------|
| `genus` | string | Genus name (e.g., `Escherichia`) |
| `species` | string | Species name (e.g., `Escherichia coli`) |
| `limit` | int | Max results (default 100) |

```bash
curl "https://plasmidnet.org/api/taxonomy?genus=Klebsiella&limit=5"
```

### GET /api/taxonomy/genera

Top genera with counts.

```bash
curl "https://plasmidnet.org/api/taxonomy/genera?limit=10"
```

### GET /api/pling/{accession}

[pling](database.md#pling-communities) community and subcommunity of one PLSDB
plasmid, with the size of both.

```bash
curl https://plasmidnet.org/api/pling/NZ_CP031107.1
```

```json
{
  "NUCCORE_ACC": "NZ_CP031107.1",
  "community": 0,
  "subcommunity": 6169,
  "pling_type": "community_0_subcommunity_6169",
  "is_hub": 0,
  "community_size": 44069,
  "subcommunity_size": 5
}
```

Hub plasmids have `"is_hub": 1` and no community. A plasmid without an
assignment returns 404.

### GET /api/pling

Plasmids of one pling community, or of one subcommunity.

| Parameter | Type | Description |
|-----------|------|-------------|
| `community` | int | Community number (required) |
| `subcommunity` | int | Subcommunity number within that community |
| `limit` | int | Max results (default 100, max 500) |

```bash
curl "https://plasmidnet.org/api/pling?community=0&subcommunity=6169"
```

Each result carries the accession, length, topology, host species, replicon
type and predicted mobility.

### GET /api/pling/stats

Number of typed plasmids, hubs, communities and subcommunities, and the DOI of
the source data.

```bash
curl https://plasmidnet.org/api/pling/stats
```

### GET /api/stats

Database summary statistics.

```bash
curl https://plasmidnet.org/api/stats
```

## Python Example

```python
import requests

BASE = "https://plasmidnet.org/api"

# Get all KPC plasmids
kpc = requests.get(f"{BASE}/amr", params={"gene": "blaKPC"}).json()
print(f"Found {kpc['count']} plasmids with blaKPC")

# Get details for a specific plasmid
p = requests.get(f"{BASE}/plasmid/NZ_CP031107.1").json()
print(f"Length: {p['nuccore']['NUCCORE_Length']} bp")
print(f"Mobility: {p['typing']['predicted_mobility']}")
print(f"AMR genes: {len(p['amr'])}")

# Search
results = requests.get(f"{BASE}/search", params={"q": "carbapenem"}).json()
for r in results["results"][:5]:
    print(f"  {r['NUCCORE_ACC']}: {r['NUCCORE_Description'][:60]}")
```

## R Example

```r
library(httr)
library(jsonlite)

base <- "https://plasmidnet.org/api"

# Get mobility distribution
mob <- fromJSON(content(GET(paste0(base, "/typing/mobility")), "text"))
print(mob)

# Search for Salmonella plasmids
sal <- fromJSON(content(GET(paste0(base, "/taxonomy?genus=Salmonella&limit=5")), "text"))
print(sal$results)
```

## Rate Limits

No authentication required. Please keep to 10 requests per second or fewer: the service runs on one small server.
