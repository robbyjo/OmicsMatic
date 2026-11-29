# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
"""Named primary-method roles; version tokens verified against full original XML."""
ROLES={
 'P136':dict(paragraphs=[37,58,64],reported_version='1.4',
  usage='Applied FINEMAP 1.4 to genome-wide significant loci using primary Japanese meta-analysis statistics and dosage LD from the first BBJ cohort via LDstore 2.0. Started with at most 10 causal variants and reran with 20 when the reported estimated count reached 10; used marginal PPI. Also fine-mapped 37 corresponding UKB traits with White British dosage LD. Reported 3,309 completed loci of 3,390, excluding 48 MHC-overlapping loci and 16 loci unsupported by conditional analysis.',
  caution='The exact estimate triggering 10-to-20 refitting, further locus accounting and author preparation need Supplementary Note 3/author code; do not infer the trigger from a generic output field. The stated MHC coordinates alone do not establish assembly. Original LDstore/dosage preparation, conditional QC, adaptive refitting and historical author inputs are distinct from a supplied-LD FINEMAP run.',
  operations=['FINEMAP summary-statistic/dosage-LD fine-mapping','reported adaptive causal-count cap','marginal PPI extraction'],
  separate=['LDstore 2.0 dosage-LD construction','Japanese meta-analysis and UKB summary preparation','MHC/conditional exclusion and unexplained residual locus accounting','author Supplementary Note 3 and custom-code workflow']),
 'P157':dict(paragraphs=[43,58,61,71,79],reported_version='1.3.1',
  usage='Fine-mapped eQTLs and other QTLs with FINEMAP 1.3.1 and susieR 0.11.43 using summary statistics and in-sample covariate-adjusted LD. The paper reports default FINEMAP parameters and reduces SuSiE effects from 10 to 5. It fits all genes regardless of minimum P, defines consensus PIP as the minimum from both programs and calls putative causal QTLs above 0.9. Downstream CLPP uses these consensus PIPs; functional enrichment also reuses GTEx minimum-PIP results.',
  caution='The SuSiE effects change is not evidence for an additional FINEMAP command override. FINEMAP fitting, SuSiE fitting, minimum-PIP consensus, colocalization/CLPP, external GTEx reuse and author low/missing-pQTL zero-filling remain separate. Do not silently use later FINEMAP/susieR editions, fill ordinary FINEMAP omissions with zero or treat an original FINEMAP PIP as the published consensus.',
  operations=['FINEMAP supplied-statistic/covariate-adjusted-LD fitting','downstream cross-method minimum-PIP rule'],
  separate=['susieR 0.11.43 fitting with 5 effects','in-sample genotype/covariate-adjusted LD preparation','minimum-PIP consensus and CLPP','external GTEx result reuse and explicitly reported author enrichment zero-filling']),
 'P220':dict(paragraphs=[23],reported_version='1.4',
  usage='Fine-mapped common-variant GWAS loci with FINEMAP 1.4 using shotgun stochastic search and at most 10 causal SNPs per locus. LDstore 2.0 computed LD using the same individuals used for each trait GWAS.',
  caution='The paragraph does not establish an author random seed, full CLI command, genome/allele preparation or a covariate-residualization procedure for LD. Same-participant LD is an author preparation requirement; a supplied LD matrix alone cannot certify that correspondence. Historical input/model parity and full paper reproduction remain unqualified.',
  operations=['FINEMAP shotgun stochastic search with reported maximum 10 causal SNPs'],
  separate=['LDstore 2.0 same-trait-participant LD construction','imputed-GWAS summary/allele/locus preparation'])
}
