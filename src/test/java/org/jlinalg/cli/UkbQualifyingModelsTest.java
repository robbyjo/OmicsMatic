/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.StringReader;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import static org.junit.jupiter.api.Assertions.*;

class UkbQualifyingModelsTest {
    private static final String HEADER = "chrom consequence kind gnomad_global gnomad_popmax gnomad_hom "
            + "ukb_maf qc_fail revel mtr_percentile gene_mtr_percentile cadd cds_overlap";
    private static final String MISS = "missense_variant";
    private static final String PTV = "frameshift_variant";
    private static final String UTR = "3_prime_UTR_variant";

    private static Map<String,String> run(boolean exempt, String consequence, String... pairs) throws IOException {
        List<String> fields = List.of(HEADER.split(" "));
        String[] values = {"X", consequence, "SNV", "0", "0", "0", "0", "0", ".25", "25", "50", "6", "0"};
        for (int i = 0; i < pairs.length; i += 2)
            values[fields.indexOf(pairs[i])] = pairs[i+1];
        var input = String.join("\t", fields) + "\n" + String.join("\t", values) + "\n";
        try (var csv = CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get()
                .parse(new StringReader(input))) {
            var result = UkbQualifyingModels.evaluate(csv.iterator().next(), exempt);
            assertEquals(UkbQualifyingModels.models(), List.copyOf(result.keySet()));
            assertEquals(31, result.size());
            return result;
        }
    }

    private static Set<String> pass(Map<String,String> result) {
        Set<String> set = new HashSet<>();
        result.forEach((key, value) -> { if (value.equals("PASS")) set.add(key); });
        return set;
    }

    @Test void consequenceClassesAndNoImplicitAnnotationMapping() throws Exception {
        assertEquals(Set.of("CDS.syn"), pass(run(false, "synonymous_variant",
                "gnomad_global", "5e-5", "ukb_maf", "0.0005", "qc_fail", "0.00005")));
        assertTrue(pass(run(false, "synonymous_variant", "qc_fail", ".000050000000000000001")).isEmpty());
        assertEquals(Set.of("CDS.UR", "CDS.Urmtr", "CDS.raredmg", "CDS.raredmgmtr",
                "CDS.flexdmg", "CDS.flexnonsynmtr", "CDS.ptvraredmg", "CDS.rec"),
                pass(run(false, "missense_variant_splice_region_variant")));
        assertEquals(Set.of("CDS.UR", "CDS.Urmtr", "CDS.flexdmg", "CDS.flexnonsynmtr", "CDS.rec"),
                pass(run(false, "protein_altering_variant")));
        assertTrue(pass(run(false, "intron_variant")).isEmpty());
        assertTrue(pass(run(false, "transcript_ablation")).contains("CDS.ptv"));
    }

    @Test void truncatingRevelChoiceDoesNotChangeStandaloneOrCombinedPtv() throws Exception {
        var strict = run(false, PTV, "revel", "NA");
        var exempt = run(true, PTV, "revel", "NA");
        for (String key : List.of("CDS.UR", "CDS.Urmtr", "CDS.flexdmg", "CDS.ptvraredmg")) {
            assertEquals("MISSING_REVEL", strict.get(key));
            assertEquals("PASS", exempt.get(key));
        }
        assertEquals(Set.of("CDS.ptv", "CDS.ptv5pct", "CDS.rec", "CDS.flexnonsynmtr",
                "CDS_UTR.ptv_UR", "CDS_UTR.ptv_Flex"), pass(strict));
        assertEquals("MISSING_REVEL", run(true, MISS, "revel", "NA").get("CDS.ptvraredmg"));
        assertEquals(Set.of("CDS.ptv5pct"), pass(run(false, PTV, "ukb_maf", ".05",
                "gnomad_popmax", ".05", "qc_fail", ".005", "gnomad_global", "NA")));
    }

    @Test void frequencySourcesAndCombinedMissenseLimits() throws Exception {
        var edge = run(false, MISS, "gnomad_global", ".00005", "gnomad_popmax", ".0005",
                "ukb_maf", ".00025", "qc_fail", ".0001");
        assertEquals("PASS", edge.get("CDS.ptvraredmg"));
        assertEquals("QC_FAIL", edge.get("CDS.raredmg"));
        var high = run(false, MISS, "gnomad_global", ".00005", "gnomad_popmax", ".00051",
                "ukb_maf", ".00025", "qc_fail", ".00005");
        assertEquals("GNOMAD_POPMAX", high.get("CDS.ptvraredmg"));
        assertEquals("PASS", high.get("CDS.raredmg"));
        assertEquals("PASS", run(false, MISS, "ukb_maf", ".00005", "qc_fail", ".00001").get("CDS.UR"));
        assertEquals("GNOMAD_GLOBAL", run(false, MISS, "gnomad_global", "1e-15").get("CDS.UR"));
        assertEquals("REVEL", run(false, MISS, "revel", ".2499999999999999999").get("CDS.UR"));
        assertEquals("PASS", run(false, MISS, "gnomad_global", "NA", "gnomad_popmax", ".001",
                "ukb_maf", ".001", "qc_fail", ".0001").get("CDS.flexdmg"));
    }

    @Test void mtrEitherScaleAndMissingValues() throws Exception {
        var global = run(false, MISS, "gene_mtr_percentile", "NA");
        var gene = run(false, MISS, "mtr_percentile", "NA");
        var unknown = run(false, MISS, "mtr_percentile", "26", "gene_mtr_percentile", "NA");
        var fail = run(false, MISS, "mtr_percentile", "26", "gene_mtr_percentile", "51");
        for (String model : List.of("CDS.Urmtr", "CDS.raredmgmtr", "CDS.flexnonsynmtr")) {
            assertEquals("PASS", global.get(model));
            assertEquals("PASS", gene.get(model));
            assertEquals("MISSING_GENE_MTR", unknown.get(model));
            assertEquals("MTR", fail.get(model));
        }
        assertEquals("PASS", run(false, MISS, "revel", "NA").get("CDS.flexnonsynmtr"));
        assertEquals("MISSING_GNOMAD_GLOBAL", run(false, MISS, "gnomad_global", "NA").get("CDS.UR"));
    }

    @Test void recessiveVariantLimitsBeforeCallingCarriers() throws Exception {
        var edge = run(false, MISS, "gnomad_popmax", ".01", "ukb_maf", ".01", "qc_fail", ".001",
                "gnomad_hom", "10", "gnomad_global", "NA", "revel", "NA");
        assertEquals(Set.of("CDS.rec"), pass(edge));
        assertEquals("GNOMAD_HOM", run(false, PTV, "gnomad_hom", "11").get("CDS.rec"));
        assertEquals("MISSING_GNOMAD_HOM", run(false, PTV, "gnomad_hom", "NA").get("CDS.rec"));
    }

    @Test void untranslatedCategoriesStrictCaddIndelsAndCodingOverlap() throws Exception {
        var both = run(false, "5_prime_UTR_premature_start_codon_gain_variant&" + UTR,
                "kind", "INDEL", "ukb_maf", ".00002", "qc_fail", ".00001", "cadd", "5.0000000000000001");
        assertEquals(20, pass(both).size());
        var onlyThree = run(false, UTR, "cadd", "5");
        assertEquals(Set.of("UTR3.UR", "UTR3.Flex", "UTR.UR", "UTR.Flex",
                "CDS_UTR.ptv_UR", "CDS_UTR.ptv_Flex"), pass(onlyThree));
        var onlyFive = run(false, "5_prime_UTR_variant", "gnomad_global", ".0001",
                "gnomad_popmax", "NA", "ukb_maf", ".00025", "qc_fail", ".00005");
        assertEquals(Set.of("UTR5.rarecadd5", "UTR.rarecadd5"), pass(onlyFive));
        assertEquals("MISSING_GNOMAD_POPMAX", onlyFive.get("CDS_UTR.ptv_Flex"));
        assertEquals("MISSING_CADD", run(false, UTR, "cadd", "NA").get("UTR.Urcadd5"));
        assertTrue(pass(run(false, UTR, "cds_overlap", "1")).isEmpty());
        assertEquals("PASS", run(false, PTV + "&" + UTR, "cds_overlap", "1").get("CDS_UTR.ptv_Flex"));
    }

    @Test void malformedOrOutOfRangeInputFailsEvenIfNotUsedByVariant() {
        Map.of("chrom", "chr1", "kind", "UNKNOWN", "cds_overlap", "NA", "gnomad_hom", "1.5",
                "revel", "1.0001", "cadd", "NaN", "qc_fail", "-1e-10", "gene_mtr_percentile", "101",
                "gnomad_popmax", ".1%").forEach((key, value) ->
                assertThrows(IOException.class, () -> run(false, PTV, key, value)));
        assertThrows(IOException.class, () -> run(false, MISS + "&"));
    }
}
