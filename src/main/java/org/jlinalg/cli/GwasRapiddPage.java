/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.*;
import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.*;
import java.time.*;
import java.time.format.DateTimeFormatter;
import java.util.*;

/** Read the v1 variant collection and the current, paginated v2 associations resource. */
final class GwasRapiddPage {
    private static final String BASE = "https://www.ebi.ac.uk/gwas/rest/api/";
    private static final int SIZE = 100;
    private static final Gson JSON = new GsonBuilder().setStrictness(Strictness.STRICT).create();
    private static final DateTimeFormatter UTC = DateTimeFormatter.ofPattern("yyyy-MM-dd HH:mm:ss")
            .withZone(ZoneOffset.UTC);
    private static final String NA = "NA";
    private GwasRapiddPage() {}

    static final String[] HEADER = {
            "variant_id", "association_id", "pvalue", "pvalue_description", "pvalue_mantissa",
            "pvalue_exponent", "multiple_snp_haplotype", "snp_interaction", "snp_type", "standard_error",
            "range", "or_per_copy_number", "beta_number", "beta_unit", "beta_direction", "beta_description",
            "last_mapping_date", "last_update_date", "accession_id", "pubmed_id", "reported_trait_json",
            "efo_traits_json", "snp_effect_allele_json", "beta", "screen_pvalue", "passes"
    };

    record Page(int total, List<Association> records) {}
    record Association(String associationId, BigDecimal p, boolean recovered, String[] values) {
        void write(VariantScoreAnalysis.TableWriter table, boolean pass) throws IOException {
            values[values.length - 1] = p == null ? NA : pass ? "TRUE" : "FALSE";
            table.printRecord((Object[]) values);
        }
    }

    static String endpoint(String rs, int index, boolean legacy) {
        return BASE + (legacy ? "singleNucleotidePolymorphisms/" + rs + "/associations"
                : "v2/associations?rs_id=" + rs + "&page=" + index + "&size=" + SIZE);
    }

    private static JsonObject object(JsonObject row, String key) throws IOException {
        if (!row.has(key) || !row.get(key).isJsonObject()) throw new IOException("Expected object " + key);
        return row.getAsJsonObject(key);
    }

    private static JsonArray array(JsonObject row, String key) throws IOException {
        if (!row.has(key) || !row.get(key).isJsonArray()) throw new IOException("Expected array " + key);
        return row.getAsJsonArray(key);
    }

    private static String text(JsonObject row, String key) throws IOException {
        var value = row.get(key);
        if (value == null || value.isJsonNull()) return NA;
        if (!value.isJsonPrimitive()) throw new IOException("Expected a scalar " + key);
        if (value.getAsJsonPrimitive().isBoolean()) return value.getAsBoolean() ? "TRUE" : "FALSE";
        String s = value.getAsString();
        return s.isBlank() || s.equals("NR") ? NA : s;
    }

    private static int integer(JsonObject row, String key) throws IOException {
        int value = Integer.parseInt(text(row, key));
        if (value < 0) throw new IOException("Negative " + key);
        return value;
    }

    private static String self(JsonObject row) throws IOException {
        return text(object(object(row, "_links"), "self"), "href");
    }

    static Page read(Path file, String rs, int index, boolean legacy) throws IOException {
        try (var reader = Files.newBufferedReader(file)) {
            JsonObject data = JSON.fromJson(reader, JsonObject.class);
            if (data == null || !endpoint(rs, index, legacy).equals(self(data)))
                throw new IOException("Page does not belong to the requested variant or index");
            var links = object(data, "_links");
            JsonArray rows = data.has("_embedded") ? array(object(data, "_embedded"), "associations")
                    : new JsonArray();
            int total;
            if (legacy) {
                if (!data.has("_embedded") || links.has("next") || links.has("prev") || data.has("page"))
                    throw new IOException("Use the complete unpaginated v1 variant response");
                total = rows.size();
            } else {
                var page = object(data, "page");
                total = integer(page, "totalElements");
                long pages = (total + (long) SIZE - 1) / SIZE;
                if (integer(page, "size") != SIZE || integer(page, "number") != index
                        || integer(page, "totalPages") != pages || index >= Math.max(1L, pages)
                        || rows.size() != Math.min(SIZE, total - (long) SIZE * index))
                    throw new IOException("Incomplete page or inconsistent pagination");
                if (index + 1 < pages) {
                    if (!endpoint(rs, index + 1, false).equals(text(object(links, "next"), "href")))
                        throw new IOException("Unexpected next page for " + rs);
                } else if (links.has("next")) throw new IOException("Unexpected continuation");
            }
            List<Association> result = new ArrayList<>();
            for (var value : rows) result.add(parse(value.getAsJsonObject(), rs, legacy));
            return new Page(total, result);
        } catch (RuntimeException | IOException ex) {
            throw new IOException("Check GWAS Catalog data for " + rs + ", page " + index + ": "
                    + ex.getMessage(), ex);
        }
    }

    private static String date(JsonObject row, String key) throws IOException {
        String raw = text(row, key);
        if (raw.equals(NA)) return NA;
        return UTC.format(OffsetDateTime.parse(raw.replaceFirst("([+-]\\d\\d)(\\d\\d)$", "$1:$2")));
    }

    private static String list(JsonObject row, String key) throws IOException {
        return !row.has(key) || row.get(key).isJsonNull() ? NA : array(row, key).toString();
    }

    private static String alleles(JsonObject row, String rs, boolean legacy) throws IOException {
        if (legacy) {
            var alleles = new JsonArray();
            for (var locus : array(row, "loci"))
                for (var allele : array(locus.getAsJsonObject(), "strongestRiskAlleles"))
                    alleles.add(text(allele.getAsJsonObject(), "riskAlleleName"));
            for (var allele : alleles) if (allele.getAsString().startsWith(rs + "-")) return alleles.toString();
        } else {
            for (var item : array(row, "snp_allele"))
                if (text(item.getAsJsonObject(), "rs_id").equals(rs)) return list(row, "snp_effect_allele");
        }
        throw new IOException("Association does not identify the requested rsID " + rs);
    }

    private static Association parse(JsonObject row, String rs, boolean legacy) throws IOException {
        String link = self(row);
        String id = legacy ? link.substring(link.lastIndexOf('/') + 1) : text(row, "association_id");
        if (!id.matches("[1-9][0-9]*") || !link.equals(BASE + (legacy ? "" : "v2/") + "associations/" + id))
            throw new IOException("Association identifier and link disagree");
        String raw = text(row, legacy ? "pvalue" : "p_value");
        String mantissa = text(row, legacy ? "pvalueMantissa" : "pvalue_mantissa");
        String exponent = text(row, legacy ? "pvalueExponent" : "pvalue_exponent");
        BigDecimal p = raw.equals(NA) ? null : new BigDecimal(raw);
        boolean recovered = p == null || p.signum() == 0;
        if (p != null && (p.signum() < 0 || p.compareTo(BigDecimal.ONE) > 0))
            throw new IOException("P value outside [0,1] for " + id);
        // EBI p_value may underflow to 0.0 or round at the threshold. Preserve the raw value too.
        if (!mantissa.equals(NA) && !exponent.equals(NA)) {
            var exact = new BigDecimal(mantissa).scaleByPowerOfTen(Integer.parseInt(exponent));
            if (exact.signum() <= 0 || exact.compareTo(BigDecimal.ONE) > 0)
                throw new IOException("Invalid P mantissa/exponent for " + id);
            if (p != null && Math.abs(p.doubleValue() - exact.doubleValue()) > 2 * Math.ulp(exact.doubleValue()))
                throw new IOException("P fields disagree for " + id);
            p = exact;
        } else if (recovered) {
            p = null;
        }
        String range = text(row, "range");
        if (Set.of("nr", "na", "[NR]").contains(range)) range = NA;
        String[] values = {rs, id, raw, text(row, legacy ? "pvalueDescription" : "pvalue_description"),
                mantissa, exponent, text(row, legacy ? "multiSnpHaplotype" : "multi_snp_haplotype"),
                text(row, legacy ? "snpInteraction" : "snp_interaction"), text(row, "snpType"),
                text(row, "standardError"), range, text(row, legacy ? "orPerCopyNum" : "or_per_copy_num"),
                text(row, "betaNum"), text(row, "betaUnit"), text(row, "betaDirection"), text(row, "description"),
                date(row, "lastMappingDate"), date(row, "lastUpdateDate"), text(row, "accession_id"),
                text(row, "pubmed_id"), list(row, "reported_trait"), list(row, "efo_traits"),
                alleles(row, rs, legacy), text(row, "beta"), p == null ? NA : p.toString(), null};
        return new Association(id, p, recovered, values);
    }
}
