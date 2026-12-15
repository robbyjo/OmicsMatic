/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;

/** Read-level terminal selection and score bounds for ancient human alignments. */
final class PmdtoolsNative {
    private static final String DIGITS = "[0-9](?:_?[0-9])*";
    // Python float(), including scientific notation and the non-finite spellings accepted in SAM Z tags.
    private static final java.util.regex.Pattern CACHED_NUMBER = java.util.regex.Pattern.compile(
            "[+-]?(?:inf(?:inity)?|nan|(?:" + DIGITS + "(?:\\.(?:" + DIGITS + ")?)?|\\." + DIGITS +
                    ")(?:[eE][+-]?" + DIGITS + ")?)", java.util.regex.Pattern.CASE_INSENSITIVE);
    private final boolean terminal, single, recompute, filter;
    private final int minBaseQ, minMapQ;
    private final int[] positions;
    private final double minimum, maximum;
    private final PmdtoolsNativeModel.Context context;
    private final Map<String,Long> skipped = new LinkedHashMap<>();
    private long input, eligible, retained, cached;
    private BufferedWriter sam, scores;

    private PmdtoolsNative(String operation, Map<String,String> options) throws IOException {
        terminal = operation.equals("terminal");
        String library = options.getOrDefault("library","double");
        if (!Set.of("double","single").contains(library)) throw new IOException("Use double or single for --library");
        single = library.equals("single");
        String existing = options.getOrDefault("existing-score","reject");
        if (!Set.of("reject","recompute").contains(existing)) throw new IOException("Use reject or recompute for --existing-score");
        recompute = existing.equals("recompute");
        minBaseQ = FollowupSupport.integer(options,"min-baseq",0,0,93);
        minMapQ = FollowupSupport.integer(options,"min-mapq",0,0,255);
        String[] parts = options.getOrDefault("positions","0,1,2,-1,-2,-3").split(",",-1);
        positions = new int[parts.length];
        for (int i=0; i<parts.length; i++) {
            try { positions[i] = Integer.parseInt(parts[i].strip()); }
            catch (NumberFormatException e) { throw new IOException("Use comma-separated integer offsets for --positions",e); }
        }
        String ctx = options.getOrDefault("context","all");
        try { context = PmdtoolsNativeModel.Context.valueOf(ctx.toUpperCase(Locale.ROOT).replace('-','_')); }
        catch (IllegalArgumentException e) { throw new IOException("Use all, cpg, exclude-cpg or udg-half for --context",e); }
        filter = terminal || options.containsKey("minimum-score") || options.containsKey("maximum-score");
        minimum = FollowupSupport.number(options,"minimum-score",-20000);
        maximum = FollowupSupport.number(options,"maximum-score",1000000);
        if (!Double.isFinite(minimum) || !Double.isFinite(maximum) || minimum>maximum)
            throw new IOException("Supply finite score bounds in increasing order");
    }

    static Set<String> options(String op) {
        return switch (op) {
            case "terminal" -> Set.of("input","out","positions","library","min-baseq","min-mapq","existing-score");
            case "score" -> Set.of("input","out","minimum-score","maximum-score","library","min-baseq","min-mapq",
                    "existing-score","context");
            default -> throw new IllegalArgumentException("Unknown native PMDtools operation " + op);
        };
    }

    static void run(String operation, Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws Exception {
        Path infile = GgdistData.file(options,"input",manifest);
        var model = new PmdtoolsNative(operation,options);
        try (BufferedWriter sam = model.filter ? Files.newBufferedWriter(dir.resolve("filtered.sam")) : null;
             BufferedWriter scores = model.terminal ? null : Files.newBufferedWriter(dir.resolve("scores.tsv"))) {
            model.sam = sam;
            model.scores = scores;
            if (scores != null) {
                scores.write("read_name\tflag\treference\tstart\tlikelihood_damaged\tlikelihood_modern\tratio\tpmd_score\tretained");
                scores.newLine();
            }
            PmdtoolsInput.read(infile,model::accept);
        }
        model.report(manifest,warnings);
    }

    private void report(Map<String,Object> manifest,List<String> warnings) {
        manifest.put("original_version","0.60");
        manifest.put("library",single ? "single" : "double");
        manifest.put("input_records",input);
        manifest.put("eligible_records",eligible);
        manifest.put("retained_records",retained);
        manifest.put("skipped_records",skipped);
        manifest.put("preexisting_ds_records",cached);
        manifest.put("min_baseq",minBaseQ);
        manifest.put("min_mapq",minMapQ);
        if (terminal) manifest.put("positions",Arrays.stream(positions).boxed().toList());
        else {
            manifest.put("context",context.name());
            if (filter) {
                manifest.put("minimum_score_inclusive",minimum);
                manifest.put("maximum_score_exclusive",maximum);
            }
        }
        if (!terminal && filter && minimum<=-10000 && maximum>=1000000)
            warnings.add("PMDtools disables SAM threshold output for these sentinel bounds. Use a minimum above -10000 or a maximum below 1000000 to select reads.");
        for (var e : skipped.entrySet()) warnings.add("PMDtools skipped " + e.getValue() + " records: " + e.getKey() + ".");
        if (cached>0) warnings.add("Reconstructed alignments carrying DS:Z from their MD tags.");
        if (input==0) warnings.add("The alignment input contained no records.");
        else if (retained==0) warnings.add("No reads met the supplied criteria. Check the library, MD tags and selected thresholds.");
    }

    private void skip(String reason) { skipped.merge(reason,1L,Long::sum); }

    private void accept(String line) throws IOException {
        if (line.startsWith("@")) {
            if (sam!=null) { sam.write(line); sam.newLine(); }
            return;
        }
        input++;
        String[] f = line.split("\t",-1);
        if (f.length<11) throw new IOException("Expected at least 11 SAM fields on alignment " + input);
        int flag, mapq;
        try { flag=Integer.parseInt(f[1]);mapq=Integer.parseInt(f[4]); }
        catch (NumberFormatException e) { throw new IOException("Invalid SAM flag or MAPQ on alignment " + input,e); }
        String qualities=f[10], cigar=f[5];
        if (qualities.length()<2) { skip("missing quality or a one-base quality string"); return; }
        if (cigar.indexOf('H')>=0 || cigar.indexOf('P')>=0 || cigar.indexOf('N')>=0) {
            skip("hard-clipped, padded or skipped-region CIGAR");
            return;
        }
        if (mapq<minMapQ) { skip("MAPQ below --min-mapq"); return; }
        String md=null;
        String cachedScore=null;
        for (int i=11; i<f.length; i++) {
            if (md==null && f[i].startsWith("MD:Z:")) md=f[i].substring(5);
            if (cachedScore==null && f[i].startsWith("DS:Z:")) cachedScore=f[i].substring(5);
        }
        if (cachedScore!=null) {
            cached++;
            if (!recompute) throw new IOException("Alignment " + input + " has a prior DS:Z. Use --existing-score recompute with an MD:Z tag to avoid legacy stale-reference reuse.");
            String token=cachedScore.strip().split("\\s+",2)[0];
            if (!CACHED_NUMBER.matcher(token).matches())
                throw new IOException("Alignment " + input + " contains a nonnumeric prior DS:Z. Correct or remove that tag before recomputing.");
        }
        if (md==null || md.isEmpty()) { skip("missing MD:Z, which can be restored with samtools calmd and the matching reference"); return; }
        PmdtoolsNativeAlignment.Oriented a;
        try { a=PmdtoolsNativeAlignment.orient(f[9],qualities,md,cigar,(flag&16)!=0); }
        catch (IOException|ArithmeticException ex) {
            throw new IOException("Cannot reconstruct alignment " + input + " (" + f[0] + "): " + ex.getMessage(),ex);
        }
        if (a.reference().chars().noneMatch(c -> c=='A' || c=='C' || c=='G' || c=='T')) {
            skip("reconstructed reference has no uppercase A, C, G or T");
            return;
        }
        if (terminal) {
            if (!PmdtoolsNativeModel.fits(positions,a.read().length()))
                throw new IOException("A --positions index is outside alignment " + input + " (" + f[0] + "). Restrict offsets or select reads long enough for every requested index.");
            eligible++;
            if (PmdtoolsNativeModel.terminal(a,positions,single,minBaseQ)) writeRetained(line);
        } else {
            var score=PmdtoolsNativeModel.score(a,single,minBaseQ,context,line.contains("UDG") && !line.contains("noUDG"));
            eligible++;
            boolean thresholdsActive = minimum > -10000 || maximum < 1000000;
            boolean pass = !filter || (thresholdsActive && score.logRatio()>=minimum && score.logRatio()<maximum);
            scores.write(String.join("\t",f[0],f[1],f[2],f[3],Double.toString(score.damaged()),Double.toString(score.modern()),
                    Double.toString(score.ratio()),Double.toString(score.logRatio()),Boolean.toString(pass)));
            scores.newLine();
            if (pass) {
                if (filter) writeRetained(recompute ? tagged(f,score.logRatio()) : line);
                else retained++;
            }
        }
    }

    private static String tagged(String[] fields,double lr) {
        StringBuilder line = new StringBuilder();
        for (int i=0; i<fields.length; i++) {
            if (i>=11 && fields[i].startsWith("DS:Z:")) continue;
            if (i>0) line.append('\t');
            line.append(fields[i]);
        }
        double rounded = new BigDecimal(lr).setScale(3,RoundingMode.HALF_EVEN).doubleValue();
        return line.append("\tDS:Z:").append(Math.copySign(rounded,lr)).toString();
    }

    private void writeRetained(String line) throws IOException {
        sam.write(line);
        sam.newLine();
        retained++;
    }
}
