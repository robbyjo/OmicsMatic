/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVFormat;
import static org.jlinalg.cli.AnalysisFileSupport.*;

/** Theoretical iBAQ denominators for already assigned human protein groups. */
final class IbaqCounts {
    private IbaqCounts() {}

    private static final String ID = "Protein IDs", COUNT = "observable_peptides";
    private static final int MAX = 30;
    private record Group(String id, int members, String leading, Integer supplied) {}
    private record Count(int length, int occurrences) {}

    static Path calculate(Map<String,String> opts, Path proteins, Path dir, Map<String,Object> manifest,
                          List<String> warnings) throws IOException {
        Pin fasta = input(opts, "fasta");
        String enzyme = FollowupSupport.required(opts, "enzyme");
        if (!Set.of("trypsin", "trypsin-p").contains(enzyme))
            throw new IOException("Choose --enzyme trypsin or trypsin-p");
        String min = FollowupSupport.required(opts, "min-length");
        if (!Set.of("6", "7").contains(min))
            throw new IOException("Choose --min-length 6 or 7 to match the analysis");
        String policy = opts.getOrDefault("group-policy", "single");
        if (!Set.of("single", "leading").contains(policy))
            throw new IOException("Choose --group-policy single or leading");
        List<Group> groups = readGroups(proteins, policy);
        Set<String> wanted = new LinkedHashSet<>();
        for (Group group : groups) wanted.add(group.leading);
        Map<String,Count> counts = readFasta(fasta.path(), wanted, Integer.parseInt(min), enzyme.equals("trypsin-p"));
        fasta.check();

        Path result = dir.resolve("counts.tsv");
        int multi = 0, checked = 0;
        try (var table = CSVFormat.TDF.print(Files.newBufferedWriter(result));
             var audit = CSVFormat.TDF.print(Files.newBufferedWriter(dir.resolve("denominator-audit.tsv")))) {
            table.printRecord(ID, COUNT);
            audit.printRecord(ID, "members", "leading_id", "length", "enzyme", "min_length", "max_length",
                    COUNT, "supplied_count");
            for (Group group : groups) {
                Count count = counts.get(group.leading);
                if (count == null)
                    throw new IOException("Missing exact FASTA accession " + group.leading + ". Check database release and isoforms");
                if (count.occurrences == 0)
                    throw new IOException("Zero observable peptides for " + group.leading + ". Check settings or supply verified counts separately");
                if (group.supplied != null) {
                    if (group.supplied != count.occurrences)
                        throw new IOException("For " + group.id + " supplied " + COUNT + " is " + group.supplied
                                + " but calculated " + count.occurrences + ". Check reference, group order and enzyme settings");
                    checked++;
                }
                if (group.members > 1) multi++;
                table.printRecord(group.id, count.occurrences);
                audit.printRecord(group.id, group.members, group.leading, count.length, enzyme, min, MAX,
                        count.occurrences, group.supplied);
            }
        }
        if (multi > 0)
            warnings.add("Used only the first accession in " + multi + " multi-ID groups. Verify group order in denominator-audit.tsv.");
        warnings.add("Calculated theoretical counts. Verify the FASTA, enzyme and length window against the study before using them.");
        manifest.put("fasta_sha256", fasta.sha256());
        manifest.put("enzyme", enzyme);
        manifest.put("min_length", Integer.parseInt(min));
        manifest.put("max_length", MAX);
        manifest.put("group_policy", policy);
        manifest.put("protein_groups", groups.size());
        manifest.put("leading_accessions", counts.size());
        manifest.put("multi_id_groups", multi);
        manifest.put("checked_counts", checked);
        manifest.put("count_method", "fully tryptic occurrences, zero missed cleavages, no initiator removal");
        return result;
    }

    private static List<Group> readGroups(Path file, String policy) throws IOException {
        var groups = new ArrayList<Group>();
        var seen = new HashSet<String>();
        try (var csv = open(file, ID)) {
            boolean supplied = csv.getHeaderMap().containsKey(COUNT);
            for (var row : csv) {
                String id = field(row, ID);
                if (!seen.add(id)) throw new IOException("Duplicate group " + id);
                String[] members = id.split(";", -1);
                var unique = new HashSet<String>();
                for (String member : members) {
                    if (member.isEmpty() || member.chars().anyMatch(Character::isWhitespace) || !unique.add(member))
                        throw new IOException("Check empty, repeated or spaced protein IDs at row " + row.getRecordNumber());
                }
                if (members.length > 1 && !policy.equals("leading"))
                    throw new IOException("Verify ID order and specify --group-policy leading for " + id
                            + " or supply a separate group count");
                groups.add(new Group(id, members.length, members[0], supplied ? positive(field(row, COUNT), COUNT) : null));
            }
        }
        if (groups.isEmpty()) throw new IOException("Supply at least one protein group");
        return groups;
    }

    private static String accession(String header) throws IOException {
        if (header.length() < 2 || Character.isWhitespace(header.charAt(1)))
            throw new IOException("Missing FASTA identifier after >");
        int end = 1;
        while (end < header.length() && !Character.isWhitespace(header.charAt(end))) end++;
        String token = header.substring(1, end);
        if (!token.startsWith("sp|") && !token.startsWith("tr|")) return token;
        String[] parts = token.split("\\|", -1);
        if (parts.length != 3 || parts[1].isEmpty() || parts[2].isEmpty())
            throw new IOException("Expected a UniProt accession and entry name in " + token);
        return parts[1];
    }

    private static Map<String,Count> readFasta(Path file, Set<String> wanted, int min, boolean beforeP)
            throws IOException {
        Map<String,Count> counts = new HashMap<>();
        try (var reader = FollowupSupport.textReader(file)) {
            String id = null;
            StringBuilder sequence = null;
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                if (line.startsWith(">")) {
                    if (sequence != null) counts.put(id, count(id, sequence, min, beforeP));
                    id = accession(line);
                    if (counts.containsKey(id)) throw new IOException("Duplicate FASTA accession " + id);
                    sequence = wanted.contains(id) ? new StringBuilder() : null;
                } else if (id == null) throw new IOException("Expected FASTA header before sequence data");
                else if (sequence != null) sequence.append(line);
            }
            if (sequence != null) counts.put(id, count(id, sequence, min, beforeP));
        }
        return counts;
    }

    private static Count count(String id, CharSequence sequence, int min, boolean beforeP) throws IOException {
        int length = sequence.length(), start = 0, occurrences = 0;
        if (length == 0) throw new IOException("Empty FASTA entry for " + id);
        for (int i = 0; i < length; i++) {
            char residue = sequence.charAt(i);
            if ("ACDEFGHIKLMNPQRSTUVWY".indexOf(residue) < 0)
                throw new IOException("Check " + id + " at position " + (i + 1) + ". Expected uppercase amino acids including U for selenocysteine");
            boolean last = i + 1 == length;
            if (last || ((residue == 'K' || residue == 'R') && (beforeP || sequence.charAt(i + 1) != 'P'))) {
                int size = i + 1 - start;
                if (size >= min && size <= MAX) occurrences++;
                start = i + 1;
            }
        }
        return new Count(length, occurrences);
    }
}
