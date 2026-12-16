/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.variant.variantcontext.VariantContext;
import htsjdk.variant.variantcontext.writer.*;
import htsjdk.variant.vcf.*;
import java.nio.file.Path;
import java.util.*;

/** The paper and its deposited script specify different policies for the same PAR1 calls. */
final class FreeBayesParFilter {
    private FreeBayesParFilter() {}

    static void filter(VCFFileReader calls, Map<String,String> opts, Path directory,
                       Map<String,Object> manifest, List<String> warnings) throws Exception {
        String source = FreeBayesProducts.choice(opts, "frequency-source", "read-support", "called-alleles", "info-af");
        boolean inclusive = FreeBayesProducts.choice(opts, "bounds", "inclusive", "exclusive").equals("inclusive");
        warnings.add("P198's script uses called allele copies AC and AN. Its Methods use read support and give no frequency denominator or endpoint convention. script.vcf and methods.vcf retain the two selections. Supply the donor's PAR1 call set from the historical calling step.");
        long total = 0, scriptCount = 0, methodsCount = 0, disagreements = 0;
        try (var script = writer(directory.resolve("script.vcf"), calls.getFileHeader());
             var methods = writer(directory.resolve("methods.vcf"), calls.getFileHeader());
             var decisions = VariantScoreAnalysis.output(directory, "decisions.tsv", "CHROM","POS","REF","ALT","QUAL","TYPE","AC","AN","RO","AO","frequency","script_pass","methods_pass");
             var it = calls.iterator()) {
            while (it.hasNext()) {
                VariantContext v = it.next();
                total++;
                boolean single = v.isBiallelic();
                String type = v.getAttributeAsString("TYPE", ".");
                long ac = single ? count(v,"AC") : -1;
                long an = count(v,"AN");
                long ro = count(v,"RO");
                long ao = single ? count(v,"AO") : -1;
                double q = v.hasLog10PError() ? v.getPhredScaledQual() : Double.NaN;
                double freq = switch (source) {
                    case "read-support" -> FreeBayesProducts.ratio(ao, ro < 0 ? -1 : ao + ro);
                    case "called-alleles" -> FreeBayesProducts.ratio(ac, an);
                    default -> single ? externalFrequency(v) : Double.NaN;
                };
                // vcfsnps checks allele lengths; vcfbiallelic removes comma-separated ALTs.
                boolean released = single && v.getReference().length() == 1 && v.getAlternateAllele(0).length() == 1
                        && q > 20 && type.equals("snp") && ac > 1 && an > ac + 1;
                boolean described = FreeBayesProducts.biallelicSnp(v) && q > 20 && ro > 2 && ao > 2
                        && FreeBayesProducts.within(freq,.25,.75,inclusive);
                if (released) { script.add(v); scriptCount++; }
                if (described) { methods.add(v); methodsCount++; }
                if (released != described) disagreements++;
                decisions.printRecord(v.getContig(),v.getStart(),v.getReference().getDisplayString(),FreeBayesProducts.alts(v),
                        FreeBayesProducts.present(q),type,FreeBayesProducts.present(ac),FreeBayesProducts.present(an),
                        FreeBayesProducts.present(ro),FreeBayesProducts.present(ao),FreeBayesProducts.present(freq),released,described);
            }
        }
        manifest.put("input_records", total);
        manifest.put("script_pass", scriptCount);
        manifest.put("methods_pass", methodsCount);
        manifest.put("disagreements", disagreements);
    }

    private static long count(VariantContext v, String key) {
        var values = v.getAttributeAsList(key);
        return values.isEmpty() ? -1 : FreeBayesProducts.count(values.get(0));
    }

    private static double externalFrequency(VariantContext v) {
        var values = v.getAttributeAsList("AF");
        if (values.isEmpty() || values.get(0).toString().equals(".")) return Double.NaN;
        double value = Double.parseDouble(values.get(0).toString());
        if (!Double.isFinite(value) || value < 0 || value > 1) throw new IllegalArgumentException("Invalid INFO/AF at " + v.getContig() + ":" + v.getStart());
        return value;
    }

    private static VariantContextWriter writer(Path output, VCFHeader header) {
        var writer = new VariantContextWriterBuilder().setOutputPath(output)
                .unsetOption(Options.INDEX_ON_THE_FLY).build();
        try { writer.writeHeader(header); return writer; }
        catch (RuntimeException e) { writer.close(); throw e; }
    }
}
