-- lit library schema, version 1.
-- One SQLite file per library (omics.sqlite, vaccine.sqlite, clinical.sqlite); every library uses this
-- same schema.  Library-specific source tables (src_*, extracted_pipelines, canonical_pipelines) are
-- created by the migration scripts, never here.
-- Timestamps are ISO-8601 UTC strings ("2026-12-08T04:50:00Z").

CREATE TABLE IF NOT EXISTS meta (
  key   TEXT PRIMARY KEY,
  value TEXT NOT NULL
);
-- Required keys: schema_version ('1'), library ('omics' | 'vaccine' | 'clinical'), created_at.

-- One row per paper.  paper_key is the first available of: 'pmcid:PMC<digits>', 'pmid:<digits>',
-- 'doi:<lowercase doi>' (see lit.ids.paper_key).
CREATE TABLE IF NOT EXISTS papers (
  paper_key        TEXT PRIMARY KEY,
  doi              TEXT,
  pmid             TEXT,
  pmcid            TEXT,
  title            TEXT,
  journal          TEXT,
  year             INTEGER,
  pub_date         TEXT,
  license_url      TEXT,
  license_class    TEXT NOT NULL DEFAULT 'unknown'
                   CHECK (license_class IN ('cc-open', 'cc-restricted', 'free-to-read', 'unknown')),
  fulltext_relpath TEXT,              -- relative to the literature root, e.g. 'fulltext/omics/PMC123.xml.gz'
  fulltext_sha256  TEXT,
  origin           TEXT NOT NULL,     -- 'migrated:<source>' | 'watch:<watch_id>' | 'manual'
  added_at         TEXT NOT NULL,
  extra_json       TEXT               -- library-specific leftovers, JSON object
);
CREATE INDEX IF NOT EXISTS idx_papers_year ON papers(year);

-- Every external identifier of a paper; all three kinds resolve to the same paper_key.
CREATE TABLE IF NOT EXISTS paper_ids (
  id_type   TEXT NOT NULL CHECK (id_type IN ('doi', 'pmid', 'pmcid')),
  id_value  TEXT NOT NULL,           -- normalized with lit.ids
  paper_key TEXT NOT NULL REFERENCES papers(paper_key),
  PRIMARY KEY (id_type, id_value)
);
CREATE INDEX IF NOT EXISTS idx_paper_ids_key ON paper_ids(paper_key);

-- One row per section.  text is NULL when the license does not allow storing full text
-- (lit.ids.may_store_fulltext).  char_len is always the length of the original text.
CREATE TABLE IF NOT EXISTS sections (
  section_id INTEGER PRIMARY KEY,
  paper_key  TEXT NOT NULL REFERENCES papers(paper_key),
  ord        INTEGER NOT NULL,
  kind       TEXT NOT NULL CHECK (kind IN ('abstract', 'introduction', 'methods', 'results', 'discussion',
                                           'limitations', 'captions', 'other')),
  heading    TEXT,                    -- heading path joined with ' > '
  text       TEXT,
  char_len   INTEGER NOT NULL,
  UNIQUE (paper_key, ord)
);
CREATE INDEX IF NOT EXISTS idx_sections_paper ON sections(paper_key);

-- Retrieval units cut from sections.text (lit.chunking).  Only exists when sections.text is stored.
CREATE TABLE IF NOT EXISTS chunks (
  chunk_id    INTEGER PRIMARY KEY,
  paper_key   TEXT NOT NULL REFERENCES papers(paper_key),
  section_id  INTEGER NOT NULL REFERENCES sections(section_id),
  ord         INTEGER NOT NULL,       -- order inside the section, from 0
  text        TEXT NOT NULL,
  char_start  INTEGER NOT NULL,       -- offsets inside sections.text
  char_end    INTEGER NOT NULL,
  text_sha256 TEXT NOT NULL,
  UNIQUE (section_id, ord)
);
CREATE INDEX IF NOT EXISTS idx_chunks_paper ON chunks(paper_key);

CREATE VIRTUAL TABLE IF NOT EXISTS chunks_fts USING fts5(
  text, content='chunks', content_rowid='chunk_id', tokenize='porter unicode61'
);
CREATE TRIGGER IF NOT EXISTS chunks_ai AFTER INSERT ON chunks BEGIN
  INSERT INTO chunks_fts(rowid, text) VALUES (new.chunk_id, new.text);
END;
CREATE TRIGGER IF NOT EXISTS chunks_ad AFTER DELETE ON chunks BEGIN
  INSERT INTO chunks_fts(chunks_fts, rowid, text) VALUES ('delete', old.chunk_id, old.text);
END;
CREATE TRIGGER IF NOT EXISTS chunks_au AFTER UPDATE ON chunks BEGIN
  INSERT INTO chunks_fts(chunks_fts, rowid, text) VALUES ('delete', old.chunk_id, old.text);
  INSERT INTO chunks_fts(rowid, text) VALUES (new.chunk_id, new.text);
END;

-- One evidence item ("证据条"): a checkable statement from one paper.
--   kind: 'did' (method / parameter), 'found' (result: direction and size), 'gap' (limitation / future work)
--   status: 'verified' = quote found verbatim (whitespace and quote characters normalized) in the stored
--           source text; 'legacy' = migrated item whose quote could not be checked or was not found.
CREATE TABLE IF NOT EXISTS atoms (
  atom_id       INTEGER PRIMARY KEY,
  paper_key     TEXT NOT NULL REFERENCES papers(paper_key),
  kind          TEXT NOT NULL CHECK (kind IN ('did', 'found', 'gap')),
  statement     TEXT NOT NULL,        -- normalized one-liner
  subject       TEXT,
  relation      TEXT,
  object        TEXT,
  value         TEXT,
  unit          TEXT,
  context_json  TEXT,                 -- JSON object: population / organism / n / design / modality / ...
  evidence_json TEXT,                 -- JSON object: type / effect / ci / p / ...
  quote         TEXT,                 -- verbatim source sentence, at most 600 characters
  section_id    INTEGER REFERENCES sections(section_id),
  quote_start   INTEGER,              -- offsets inside sections.text when the quote was located
  quote_end     INTEGER,
  section_path  TEXT,                 -- heading path text when section_id is unknown (migrated data)
  status        TEXT NOT NULL CHECK (status IN ('verified', 'legacy')),
  source        TEXT NOT NULL,        -- 'extract:<model>:<prompt_version>' | 'migrated:<table>:<row id>'
  created_at    TEXT NOT NULL,
  atom_sha256   TEXT NOT NULL UNIQUE  -- lit.db.atom_digest(...): makes every import idempotent
);
CREATE INDEX IF NOT EXISTS idx_atoms_paper ON atoms(paper_key);
CREATE INDEX IF NOT EXISTS idx_atoms_kind_rel ON atoms(kind, relation);

-- Regular (self-contained) FTS table, rowid = atom_id; written by the code that inserts atoms.
-- context_text = the values of context_json joined with ' ; '.
CREATE VIRTUAL TABLE IF NOT EXISTS atoms_fts USING fts5(
  statement, quote, context_text, tokenize='porter unicode61'
);

-- Hooks: normalized nouns that let atoms from different papers meet.
-- hook_key = '<type>:<slug>' with type in
--   tool | method | module | param | stage | stat | modality | organism | dataset | outcome | population |
--   target | platform | adjuvant | category | other
-- slug rules: lit.ids.slug().  Parameter hooks: 'param:<module or stage slug>.<parameter slug>'.
CREATE TABLE IF NOT EXISTS hooks (
  hook_key     TEXT PRIMARY KEY,
  label        TEXT NOT NULL,         -- most frequent original spelling
  aliases_json TEXT NOT NULL DEFAULT '[]'
);
CREATE TABLE IF NOT EXISTS atom_hooks (
  atom_id  INTEGER NOT NULL REFERENCES atoms(atom_id),
  hook_key TEXT NOT NULL REFERENCES hooks(hook_key),
  role     TEXT NOT NULL CHECK (role IN ('subject', 'object', 'context')),
  PRIMARY KEY (atom_id, hook_key, role)
);
CREATE INDEX IF NOT EXISTS idx_atom_hooks_hook ON atom_hooks(hook_key);

-- Embeddings.  vec = float16 little-endian, L2-normalized, length dim.  text_sha256 is the digest of the
-- exact text that was embedded (lit.embed.owner_text); a vector is stale when the digest differs.
CREATE TABLE IF NOT EXISTS vectors (
  owner_kind  TEXT NOT NULL CHECK (owner_kind IN ('chunk', 'atom', 'paper')),
  owner_id    TEXT NOT NULL,          -- chunk_id / atom_id as decimal text, or paper_key
  model       TEXT NOT NULL,
  dim         INTEGER NOT NULL,
  text_sha256 TEXT NOT NULL,
  vec         BLOB NOT NULL,
  created_at  TEXT NOT NULL,
  PRIMARY KEY (owner_kind, owner_id, model)
);

-- Watch list ("关注清单") that drives the nightly crawl.
CREATE TABLE IF NOT EXISTS watch (
  watch_id     TEXT PRIMARY KEY,
  kind         TEXT NOT NULL CHECK (kind IN ('query', 'citations', 'auto')),
  spec_json    TEXT NOT NULL,         -- {"query", "derived" | "manual"} | {"seed": "library"} | {"query", "asked", "asks"}
  daily_cap    INTEGER NOT NULL,
  enabled      INTEGER NOT NULL DEFAULT 1,
  since_date   TEXT,                  -- query watches: newest FIRST_IDATE day fully processed (YYYY-MM-DD)
  cursor       TEXT,                  -- crawl state JSON (SPEC2.md 3.4): day marks, seed check dates or one mark
  expires_at   TEXT,
  created_at   TEXT NOT NULL,
  last_run_at  TEXT,
  last_added   INTEGER
);

-- Collisions found when new atoms arrive ("变化回执" is built from these).
CREATE TABLE IF NOT EXISTS signals (
  signal_id     INTEGER PRIMARY KEY,
  kind          TEXT NOT NULL CHECK (kind IN ('conflict', 'outlier', 'first_seen', 'gap_answered')),
  hook_key      TEXT,
  atom_id       INTEGER NOT NULL REFERENCES atoms(atom_id),
  other_atom_id INTEGER,
  detail_json   TEXT,
  created_at    TEXT NOT NULL,
  UNIQUE (kind, atom_id, other_atom_id)
);

-- One row per paper the extractor has handled; a paper is extracted again only when the prompt version
-- changes or an earlier attempt failed (up to the configured number of attempts).
CREATE TABLE IF NOT EXISTS extractions (
  paper_key      TEXT PRIMARY KEY REFERENCES papers(paper_key),
  prompt_version TEXT NOT NULL,
  model          TEXT,
  status         TEXT NOT NULL CHECK (status IN ('done', 'failed', 'skipped')),
  atoms_added    INTEGER NOT NULL DEFAULT 0,
  atoms_dropped  INTEGER NOT NULL DEFAULT 0,
  attempts       INTEGER NOT NULL DEFAULT 0,
  note           TEXT,
  updated_at     TEXT NOT NULL
);

-- Every candidate the crawler has judged, so nothing is fetched or judged twice.
CREATE TABLE IF NOT EXISTS crawl_seen (
  source_id  TEXT PRIMARY KEY,         -- paper_key form of the candidate: 'pmcid:PMC..' | 'pmid:..' | 'doi:..'
  watch_id   TEXT,
  outcome    TEXT NOT NULL CHECK (outcome IN ('stored', 'duplicate', 'licence', 'gate', 'no_fulltext')),
  detail     TEXT,
  at         TEXT NOT NULL
);

-- Bookkeeping for every scheduled or manual job.
CREATE TABLE IF NOT EXISTS runs (
  run_id      INTEGER PRIMARY KEY,
  job         TEXT NOT NULL,
  started_at  TEXT NOT NULL,
  finished_at TEXT,
  status      TEXT,                   -- 'ok' | 'partial' | 'failed'
  counts_json TEXT,
  note        TEXT
);
