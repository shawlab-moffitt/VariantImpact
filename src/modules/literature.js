/**
 * literature.js — curated variant knowledge and its citations.
 *
 * Deliberately NOT a keyword search of the literature. UniProt curators have
 * already read these papers and tied each statement to a specific residue, so
 * what this module surfaces is curated evidence (ANNOTATED), not a guess at
 * relevance. A PubMed search over "BRAF V600E" would return thousands of
 * papers and tell the reader nothing about which ones establish what.
 *
 * Citations are resolved from the entry's own reference list, so no extra
 * request is made and every title shown is one UniProt cited for this protein.
 */

import { annotated, unavailable } from '../core/evidence.js';
import { AA1_TO_3 } from '../core/seq.js';

/** Index an entry's references by PubMed id. */
export function indexReferences(entryJson) {
  const byPmid = new Map();
  for (const ref of (entryJson?.references || [])) {
    const c = ref.citation || {};
    const pmid = (c.citationCrossReferences || [])
      .find((x) => x.database === 'PubMed')?.id;
    if (!pmid) continue;
    const doi = (c.citationCrossReferences || []).find((x) => x.database === 'DOI')?.id;
    byPmid.set(String(pmid), {
      pmid: String(pmid),
      title: c.title || null,
      authors: c.authors || [],
      journal: c.journal || null,
      year: (c.publicationDate || '').slice(0, 4) || null,
      doi: doi || null,
      url: `https://pubmed.ncbi.nlm.nih.gov/${pmid}/`,
    });
  }
  return byPmid;
}

const pmidsOf = (feature) =>
  (feature.evidences || [])
    .filter((e) => e.source === 'PubMed' && e.id)
    .map((e) => String(e.id));

/**
 * Curated natural-variant records at (or near) the substituted residue.
 *
 * @param {Object} entryJson  raw UniProt entry JSON
 * @param {Object} change     { position, from, to }
 */
export function curatedVariants(entryJson, change, { window = 0 } = {}) {
  if (!entryJson) return unavailable('no UniProt entry was loaded for this protein');
  if (!change?.position) return unavailable('no protein-level position to look up');

  const refs = indexReferences(entryJson);
  const feats = (entryJson.features || []).filter((f) =>
    f.type === 'Natural variant' &&
    Math.abs((f.location?.start?.value ?? -1) - change.position) <= window
  );
  if (!feats.length) {
    return unavailable(
      `UniProt ${entryJson.primaryAccession || ''} records no curated natural ` +
      `variant at residue ${change.position}. That is an absence of curation, ` +
      `not evidence the variant is unreported.`.trim()
    );
  }

  const records = feats.map((f) => {
    const alt = f.alternativeSequence?.alternativeSequences || [];
    const matchesOurs = change.to ? alt.includes(change.to) : false;
    return {
      position: f.location.start.value,
      from: f.alternativeSequence?.originalSequence || change.from,
      to: alt,
      isThisVariant: matchesOurs,
      description: f.description || '',
      dbSnp: /dbSNP:(rs\d+)/.exec(f.description || '')?.[1] || null,
      citations: pmidsOf(f).map((p) => refs.get(p) || { pmid: p, url: `https://pubmed.ncbi.nlm.nih.gov/${p}/` }),
    };
  });

  // The exact substitution first, then others at the same residue.
  records.sort((a, b) => (b.isThisVariant - a.isThisVariant) || (a.position - b.position));
  const exact = records.find((r) => r.isThisVariant) || null;

  return annotated(records, {
    source: `UniProt ${entryJson.primaryAccession || ''} curated natural variants`.trim(),
    method:
      `natural-variant features annotated at residue ${change.position}, with ` +
      `the PubMed references UniProt curators cited as evidence for each`,
    detail: {
      exactMatch: !!exact,
      totalCitations: records.reduce((n, r) => n + r.citations.length, 0),
      interpretation: exact
        ? `the exact substitution ${AA1_TO_3[change.from] || change.from}${change.position}` +
          `${AA1_TO_3[change.to] || change.to} is curated here, with ` +
          `${exact.citations.length} cited reference(s)`
        : `this residue carries curated variant annotation, but not for the ` +
          `substitution requested; the records below describe other changes at ` +
          `the same position`,
    },
  });
}

/**
 * A literature search is offered as a link rather than performed, because
 * relevance ranking is not something this application can justify.
 */
export function searchLinks(geneSymbol, change) {
  if (!geneSymbol || !change?.position) return unavailable('no gene or position for a search');
  const term = `${geneSymbol} ${change.from}${change.position}${change.to || ''}`.trim();
  return annotated(
    [
      { name: 'PubMed', url: `https://pubmed.ncbi.nlm.nih.gov/?term=${encodeURIComponent(term)}` },
      { name: 'Europe PMC', url: `https://europepmc.org/search?query=${encodeURIComponent(term)}` },
      { name: 'ClinVar', url: `https://www.ncbi.nlm.nih.gov/clinvar/?term=${encodeURIComponent(term)}` },
      { name: 'gnomAD', url: `https://gnomad.broadinstitute.org/gene/${encodeURIComponent(geneSymbol)}` },
      { name: 'COSMIC', url: `https://cancer.sanger.ac.uk/cosmic/search?q=${encodeURIComponent(term)}` },
    ],
    {
      source: 'constructed query links',
      method:
        `search URLs for "${term}". These are links, not results: this ` +
        `application does not rank literature relevance and does not claim ` +
        `the hits are about this variant`,
    }
  );
}
