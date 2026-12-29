/**
 * uniprot.js — protein features from the UniProt REST API.
 * https://rest.uniprot.org — public, CORS-enabled.
 */

import { getURL, FetchError } from './http.js';

export const UNIPROT_BASE = 'https://rest.uniprot.org';

/** Reviewed human entry for a gene symbol. */
export async function findAccession(geneSymbol) {
  const q = `gene_exact:${geneSymbol} AND organism_id:9606 AND reviewed:true`;
  const url = `${UNIPROT_BASE}/uniprotkb/search?query=${encodeURIComponent(q)}` +
              `&fields=accession,id,protein_name,length,gene_primary&format=json&size=5`;
  const { data } = await getURL(url);
  const hits = (data && data.results) || [];
  if (!hits.length) throw new FetchError(`no reviewed UniProt entry for gene "${geneSymbol}"`, { url });
  return hits.map((h) => ({
    accession: h.primaryAccession,
    entryName: h.uniProtkbId,
    name: h.proteinDescription?.recommendedName?.fullName?.value
       || h.proteinDescription?.submissionNames?.[0]?.fullName?.value || h.uniProtkbId,
    length: h.sequence?.length ?? null,
    gene: h.genes?.[0]?.geneName?.value ?? geneSymbol,
  }));
}

/**
 * UniProt's JSON API reports feature types as human-readable strings
 * ("Modified residue"), NOT the short codes of the flat-file format
 * ("MOD_RES"). Both vocabularies are listed here: matching only the short
 * codes silently yields zero features, which is a failure mode that looks
 * exactly like a protein having no annotation.
 */
export const FEATURE_GROUPS = Object.freeze({
  modification: [
    'Modified residue', 'Glycosylation', 'Lipidation', 'Cross-link', 'Disulfide bond',
    'MOD_RES', 'CARBOHYD', 'LIPID', 'CROSSLNK', 'DISULFID',
  ],
  domain: [
    'Domain', 'Region', 'Repeat', 'Zinc finger', 'Coiled coil', 'Motif',
    'Compositional bias',
    'DOMAIN', 'REGION', 'REPEAT', 'ZN_FING', 'COILED', 'MOTIF', 'COMPBIAS',
  ],
  topology: [
    'Transmembrane', 'Intramembrane', 'Topological domain', 'Signal',
    'Transit peptide', 'Propeptide',
    'TRANSMEM', 'INTRAMEM', 'TOPO_DOM', 'SIGNAL', 'TRANSIT', 'PROPEP',
  ],
  site: [
    'Active site', 'Binding site', 'Site', 'DNA binding', 'Calcium binding',
    'Nucleotide binding', 'Metal binding',
    'ACT_SITE', 'BINDING', 'SITE', 'METAL', 'CA_BIND', 'NP_BIND', 'DNA_BIND',
  ],
  structure: ['Helix', 'Beta strand', 'Turn', 'HELIX', 'STRAND', 'TURN'],
  variant: ['Natural variant', 'Mutagenesis', 'VARIANT', 'MUTAGEN'],
  chain: ['Chain', 'Peptide', 'Initiator methionine', 'CHAIN', 'PEPTIDE', 'INIT_MET'],
});

export function featureGroupOf(type) {
  for (const [g, types] of Object.entries(FEATURE_GROUPS)) {
    if (types.includes(type)) return g;
  }
  return 'other';
}

/** Full entry with normalised features. */
export async function fetchEntry(accession) {
  const url = `${UNIPROT_BASE}/uniprotkb/${encodeURIComponent(accession)}.json`;
  const { data } = await getURL(url);
  if (!data || !data.primaryAccession) {
    throw new FetchError(`no UniProt entry for "${accession}"`, { url });
  }
  const features = (data.features || []).map((f) => ({
    type: f.type,
    group: featureGroupOf(f.type),
    start: f.location?.start?.value ?? null,
    end: f.location?.end?.value ?? null,
    position: (f.location?.start?.value === f.location?.end?.value)
      ? f.location?.start?.value ?? null : null,
    description: f.description || '',
    evidence: (f.evidences || []).map((e) => e.evidenceCode).join(','),
    hasExperimentalEvidence: (f.evidences || []).some((e) =>
      e.evidenceCode === 'ECO:0000269' || e.evidenceCode === 'ECO:0007744'),
    accession,
  }));
  const pdb = (data.uniProtKBCrossReferences || [])
    .filter((x) => x.database === 'PDB')
    .map((x) => ({
      id: x.id,
      method: x.properties?.find((p) => p.key === 'Method')?.value,
      resolution: x.properties?.find((p) => p.key === 'Resolution')?.value,
      chains: x.properties?.find((p) => p.key === 'Chains')?.value,
    }));
  return {
    accession: data.primaryAccession,
    entryName: data.uniProtkbId,
    name: data.proteinDescription?.recommendedName?.fullName?.value || data.uniProtkbId,
    sequence: data.sequence?.value || null,
    length: data.sequence?.length ?? null,
    features, pdb,
    // Kept so the literature module can resolve evidence PubMed ids against
    // the entry's own reference list, with no further request.
    raw: data,
    source: `UniProt ${data.primaryAccession} (${data.entryType || 'UniProtKB'})`,
  };
}

/**
 * Subcellular locations, from the entry's SUBCELLULAR LOCATION comments.
 *
 * These describe the protein, not the variant: a residue change does not
 * move a protein unless something downstream says so. Evidence codes are
 * kept because many of these are inferred by similarity, and a localisation
 * asserted from homology should not read like one that was observed.
 */
export function subcellularLocations(entry) {
  const comments = entry?.raw?.comments || [];
  const out = [];
  for (const c of comments) {
    if (c.commentType !== 'SUBCELLULAR LOCATION') continue;
    for (const sl of c.subcellularLocations || []) {
      const ev = (sl.location?.evidences || []).map((e) => e.evidenceCode);
      out.push({
        location: sl.location?.value || null,
        topology: sl.topology?.value || null,
        note: (c.note?.texts || []).map((t) => t.value).join(' ') || '',
        evidence: ev.join(','),
        hasExperimentalEvidence: ev.some(
          (e) => e === 'ECO:0000269' || e === 'ECO:0007744'),
      });
    }
  }
  // The same location can be listed under several isoforms or molecules.
  const seen = new Set();
  return out.filter((l) => {
    if (!l.location) return false;
    const k = `${l.location}|${l.topology || ''}`;
    if (seen.has(k)) return false;
    seen.add(k);
    return true;
  });
}

/** Features overlapping a residue position. */
export function featuresAt(features, position, { window = 0 } = {}) {
  return features.filter((f) => {
    const s = f.start ?? f.position, e = f.end ?? f.position;
    if (s === null || e === null) return false;
    return position >= s - window && position <= e + window;
  });
}

/**
 * Cross-check: does the UniProt sequence agree with our translation?
 * Disagreement usually means the Ensembl transcript is a different isoform.
 */
export function reconcileSequence(ourPeptide, uniprotSequence) {
  if (!ourPeptide || !uniprotSequence) {
    return { ok: false, reason: 'one of the sequences is unavailable' };
  }
  if (ourPeptide === uniprotSequence) return { ok: true, length: ourPeptide.length };
  let firstDiff = -1;
  for (let i = 0; i < Math.max(ourPeptide.length, uniprotSequence.length); i++) {
    if (ourPeptide[i] !== uniprotSequence[i]) { firstDiff = i + 1; break; }
  }
  return {
    ok: false,
    reason:
      `the translated transcript (${ourPeptide.length} aa) does not match the ` +
      `UniProt canonical sequence (${uniprotSequence.length} aa); first ` +
      `difference at residue ${firstDiff}. Residue numbering from UniProt ` +
      `features may not correspond to this transcript — choose the MANE ` +
      `transcript or the matching isoform.`,
    firstDiff,
  };
}
