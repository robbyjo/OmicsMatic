/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Score supplied memberships from distinct peptide posterior error probabilities. */
final class ProteinPeptideScore {
    private ProteinPeptideScore() {}
    private static final Pattern ID = Pattern.compile("0|[1-9][0-9]*");
    private static final Pattern SEQUENCE = Pattern.compile("[A-Z]+");
    private static final double CEILING = -Math.log10(Double.MIN_VALUE);

    // Consume the reverse map as groups arrive to check both directions in one pass.
    private static final class Peptide {
        final double pep;
        final boolean unique;
        final Set<String> remaining = new HashSet<>();
        boolean owned;

        Peptide(String id, double pep, boolean unique, String groups) throws IOException {
            this.pep = pep;
            this.unique = unique;
            for (String g : groups.split(";",-1))
                if (!ID.matcher(g).matches() || !remaining.add(g))
                    throw new IOException("Invalid or duplicate group ID for peptide " + id);
            if (unique && remaining.size()!=1)
                throw new IOException("Unique peptide " + id + " links to multiple groups");
        }

        boolean take(String group, String id, String flag, String mode) throws IOException {
            if (!remaining.remove(group))
                throw new IOException("Duplicate or inconsistent membership for group " + group + ", peptide " + id);
            boolean razor = switch (flag) {
                case "True" -> true;
                case "False" -> false;
                default -> throw new IOException("Expected True or False for peptide " + id);
            };
            if (razor && owned) throw new IOException("Multiple razor groups for peptide " + id);
            owned |= razor;
            return switch (mode) {
                case "all" -> true;
                case "unique" -> unique;
                default -> razor;
            };
        }
    }

    private static double decimal(String value, String label, boolean probability) throws IOException {
        try {
            var x = new BigDecimal(value);
            double d = x.doubleValue();
            if (Double.isFinite(d) && (d!=0 || x.signum()==0)
                    && (!probability || x.signum()>=0 && x.compareTo(BigDecimal.ONE)<=0)) return d;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected a finite, representable " + label + (probability ? " in [0,1]" : ""));
    }

    private static List<String> columns(BufferedReader in, String... required) throws IOException {
        String header = in.readLine();
        if (header==null) throw new IOException("Missing header");
        var cols = Arrays.asList(header.split("\t",-1));
        if (cols.stream().anyMatch(String::isBlank) || new HashSet<>(cols).size()!=cols.size()
                || !cols.containsAll(List.of(required)))
            throw new IOException("Supply unique tab-separated columns including " + Arrays.toString(required));
        return cols;
    }

    private static String[] fields(String line, int count, int id, int row) throws IOException {
        String[] f = line.split("\t",-1);
        if (f.length!=count || !ID.matcher(f[id]).matches())
            throw new IOException("Check the column count and nonnegative integer id at row " + row);
        return f;
    }

    private static Map<String,Peptide> readPeptides(Pin file) throws IOException {
        var peptides = new LinkedHashMap<String,Peptide>();
        var sequences = new HashSet<String>();
        try (var in = FollowupSupport.textReader(file.path())) {
            var cols = columns(in,"id","Sequence","PEP","Protein group IDs","Unique (Groups)");
            int id = cols.indexOf("id"), seq = cols.indexOf("Sequence"), prob = cols.indexOf("PEP"),
                    groups = cols.indexOf("Protein group IDs"), unique = cols.indexOf("Unique (Groups)");
            for (String line; (line=in.readLine())!=null;) {
                String[] f = fields(line,cols.size(),id,peptides.size()+2);
                if (!SEQUENCE.matcher(f[seq]).matches() || !sequences.add(f[seq]))
                    throw new IOException("Supply one row per unmodified uppercase peptide sequence. Check peptide " + f[id]);
                boolean only = switch (f[unique]) {
                    case "yes" -> true;
                    case "no" -> false;
                    default -> throw new IOException("Expected yes or no for Unique (Groups) at peptide " + f[id]);
                };
                var peptide = new Peptide(f[id],decimal(f[prob],"PEP for peptide " + f[id],true),only,f[groups]);
                if (peptides.putIfAbsent(f[id],peptide)!=null) throw new IOException("Duplicate peptide id " + f[id]);
            }
        }
        if (peptides.isEmpty()) throw new IOException("Supply peptide rows");
        return peptides;
    }

    static void run(Path dir, Map<String,String> opts, Map<String,Object> meta, List<String> warnings)
            throws IOException {
        String mode = opts.getOrDefault("assignment","razor");
        if (!Set.of("all","unique","razor").contains(mode))
            throw new IOException("Choose --assignment razor, unique or all");
        double divisor = decimal(opts.getOrDefault("divisor","1"),"divisor",true);
        if (divisor==0) throw new IOException("Use a positive --divisor up to 1");
        boolean cap = switch (opts.getOrDefault("cap","none")) {
            case "double" -> true;
            case "none" -> false;
            default -> throw new IOException("Choose --cap none or double");
        };
        Pin groups = input(opts,"input"), source = input(opts,"peptides");
        var peptides = readPeptides(source);
        long singleShared = peptides.values().stream().filter(p -> !p.unique && p.remaining.size()==1).count();
        var seen = new HashSet<String>();
        int sites = 0, empty = 0, zeros = 0, capped = 0, negative = 0;
        long links = 0;
        try (var in = FollowupSupport.textReader(groups.path());
             var out = output(dir,"scores.tsv","id","status","used_peptides","zero_peps","raw_score",
                     "score","reported_score","delta");
             var sink = Files.newBufferedWriter(dir.resolve("rescored.tsv"))) {
            var c = columns(in,"id","Peptide IDs","Peptide is razor","Only identified by site",
                    "Reverse","Potential contaminant","Score");
            int id = c.indexOf("id"), ids = c.indexOf("Peptide IDs"), razors = c.indexOf("Peptide is razor"),
                    site = c.indexOf("Only identified by site"), original = c.indexOf("Score"), q = c.indexOf("Q-value");
            int[] flags = {site,c.indexOf("Reverse"),c.indexOf("Potential contaminant")};
            if (c.contains("Original Score") || c.contains("Original Q-value"))
                throw new IOException("Reserved column name. Start with the original export");
            c.set(original,"Original Score");
            if (q>=0) c.set(q,"Original Q-value");
            sink.write(String.join("\t",c)+"\tScore\n");
            for (String line; (line=in.readLine())!=null;) {
                String[] f = fields(line,c.size(),id,seen.size()+2);
                String group = f[id];
                if (!seen.add(group)) throw new IOException("Duplicate group id " + group);
                for (int col : flags)
                    if (!f[col].isEmpty() && !f[col].equals("+"))
                        throw new IOException("Expected + or an empty flag for " + c.get(col) + " at group " + group);
                double reported = decimal(f[original],"Score for group " + group,false);
                if (q>=0) decimal(f[q],"Q-value for group " + group,true);
                String[] members = f[ids].split(";",-1), owner = f[razors].split(";",-1);
                if (members.length!=owner.length)
                    throw new IOException("Align Peptide IDs and Peptide is razor for group " + group);
                boolean excluded = !f[site].isEmpty();
                double[] probs = new double[members.length];
                int used = 0, zero = 0;
                for (int j=0;j<members.length;j++) {
                    String key = members[j];
                    Peptide p = peptides.get(key);
                    if (p==null) throw new IOException("Missing peptide ID " + key + " for group " + group);
                    links++;
                    if (p.take(group,key,owner[j],mode) && !excluded) {
                        probs[used++] = p.pep;
                        if (p.pep==0) zero++;
                    }
                }
                if (used==0) {
                    if (excluded) sites++; else empty++;
                    out.printRecord(group,excluded ? "SITE_ONLY" : "NO_PEPTIDES",0,0,"NA","NA",f[original],"NA");
                    continue;
                }
                // Same order for equivalent memberships. Avoid multiplying small probabilities.
                Arrays.sort(probs,0,used);
                double sum = 0;
                for (int i=0;i<used;i++) sum -= Math.log10(probs[i]+Double.MIN_VALUE);
                double raw = sum + used*Math.log10(divisor);
                double score = cap ? Math.min(CEILING,raw) : raw;
                if (score!=raw) capped++;
                if (score<0) negative++;
                zeros += zero;
                out.printRecord(group,"SCORED",used,zero,raw,score,f[original],score-reported);
                sink.write(line);
                sink.write('\t');
                sink.write(Double.toString(score));
                sink.write('\n');
            }
        }
        if (seen.isEmpty()) throw new IOException("Supply protein groups");
        for (var e : peptides.entrySet()) {
            if (!e.getValue().remaining.isEmpty())
                throw new IOException("Missing reciprocal group membership for peptide " + e.getKey());
            if (!e.getValue().owned) throw new IOException("Missing razor owner for peptide " + e.getKey());
        }
        groups.check();
        source.check();
        int scored = seen.size()-sites-empty;
        warnings.add("Independent multPEP scores for supplied groups. Licensed MaxQuant search skipped. "
                + "Review the divisor, assignments and source filtering before estimating FDR. "
                + "Original Q-values apply only to the original scores.");
        if (mode.equals("all")) warnings.add("Shared peptides contribute to multiple groups. Interpret ranks with care.");
        if (singleShared>0) warnings.add(singleShared+" peptides marked non-unique link to only one exported group. "
                + "The unique rule uses the supplied flag.");
        if (zeros>0) warnings.add(zeros+" included zero PEP entries use the smallest positive double for the logarithm. Check source precision.");
        if (capped>0) warnings.add(capped+" scores reached the requested ceiling. Review raw_score and tied ranks.");
        if (negative>0) warnings.add(negative+" scores are negative. To preserve these ranks use protein-groups fdr --signed-scores yes.");
        if (sites+empty>0) warnings.add(sites+" site-only and "+empty+" groups without eligible peptides omitted from rescored.tsv. Review scores.tsv.");
        if (scored==0) warnings.add("NO_RESULT. No eligible groups. Review the assignment policy and input flags before proceeding.");
        meta.put("input_sha256",groups.sha256());
        meta.put("peptides_sha256",source.sha256());
        meta.put("assignment",mode);
        meta.put("divisor",divisor);
        meta.put("cap",cap ? "double" : "none");
        meta.put("peptides",peptides.size());
        meta.put("memberships",links);
        meta.put("nonunique_single_group",singleShared);
        meta.put("groups",seen.size());
        meta.put("scored",scored);
        meta.put("site_only",sites);
        meta.put("no_peptides",empty);
        meta.put("zero_pep_entries",zeros);
        meta.put("capped",capped);
        meta.put("negative",negative);
    }
}
