/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.cli.DellyTiles.Tile;

/** Figure 3 cell selection and highlighted loci. Each cell retains the uncapped count. */
final class DellyTileMap {
    private DellyTileMap() {}

    static void write(Path dir, List<Tile> grid, Map<Integer,Integer> counts, boolean imported) throws IOException {
        draw(dir,"autosomes","Autosomes",grid.stream()
                .filter(t -> !Set.of("chrX","chrY").contains(t.chrom())).toList(),counts,imported,Set.of(),Set.of());
        Set<String> first = Set.of("chr8:35000001-40000000","chr11:65000001-70000000");
        draw(dir,"chr8-chr11","Chromosomes 8 and 11",subset(grid,"chr8","chr11"),counts,imported,first,
                Set.of("chr8:35000001-40000000","chr11:65000001-70000000","chr11:75000001-80000000"));
        draw(dir,"chr17-chr20","Chromosomes 17 and 20",subset(grid,"chr17","chr20"),counts,imported,
                Set.of("chr17:35000001-40000000","chr17:65000001-70000000"),
                Set.of("chr20:50000001-55000000","chr20:60000001-64444167"));
    }

    private static List<Tile> subset(List<Tile> all,String a,String b) {
        return all.stream().filter(t -> t.chrom().equals(a) || t.chrom().equals(b)).toList();
    }

    private static final String[] SCALE = {
        "#255394","#3065a4","#4177b6","#588ac3","#72a0ce","#8fb6d9","#abcbe3","#c0dbe8","#d7e7ec","#e6eff1",
        "#f7e8d7","#f7d7bd","#f5c09f","#eea680","#e68a67","#d96b50","#c64c40","#ae3238","#922035","#72152e"
    };

    private static String num(double x) {
        return String.format(Locale.ROOT,"%.3f",x);
    }

    private static void draw(Path dir, String name, String title, List<Tile> tiles, Map<Integer,Integer> counts,
                             boolean imported, Set<String> vertical, Set<String> horizontal) throws IOException {
        int size = tiles.size(), positive = 0, missing = 0, peak = 0;
        double step = 740.0 / size;
        StringBuilder cells = new StringBuilder(), lines = new StringBuilder(), labels = new StringBuilder();
        for (int i = 0; i < size; i++) {
            Tile a = tiles.get(i);
            int end = i;
            if (i == 0 || !tiles.get(i-1).chrom().equals(a.chrom())) {
                while (end+1 < size && tiles.get(end+1).chrom().equals(a.chrom())) end++;
                String start = num(i*step), bottom = num(740-i*step);
                lines.append("<path stroke='#99adb9' stroke-width='0.65' d='M").append(start)
                        .append(" 0V").append(bottom).append("H0'/>\n");
                double center = (i+end+1)*step/2;
                String label = a.chrom().substring(3);
                labels.append("<text x='").append(num(center)).append("' y='-10'>").append(label)
                        .append("</text><text x='-19' y='").append(num(744-center)).append("'>")
                        .append(label).append("</text>\n");
            }
            if (vertical.contains(a.label()))
                lines.append("<path data-x='").append(a.label()).append("' stroke='#476374' stroke-dasharray='4 3' d='M")
                        .append(num((i+.5)*step)).append(" 0V").append(num(740-i*step)).append("'/>\n");
            if (horizontal.contains(a.label()))
                lines.append("<path data-y='").append(a.label()).append("' stroke='#476374' stroke-dasharray='4 3' d='M0 ")
                        .append(num(740-(i+.5)*step)).append("H").append(num((i+1)*step)).append("'/>\n");
            for (int j = i; j < size; j++) {
                Tile b = tiles.get(j);
                Integer value = counts.get(DellyTiles.key(a,b));
                if (value == null) {
                    if (imported) missing++;
                    continue;
                }
                if (value == 0 && !imported) continue;
                if (value > 0) positive++;
                peak = Math.max(peak,value);
                cells.append("<rect data-i='").append(i).append("' data-j='").append(j).append("' data-n='")
                        .append(value).append("' fill='").append(value == 0 ? "#ffffff" : SCALE[Math.min(value,20)-1])
                        .append("' x='").append(i).append("' y='").append(size-j-1)
                        .append("' width='1' height='1'><title>").append(a.label()).append(" / ")
                        .append(b.label()).append(" · n = ").append(value).append("</title></rect>\n");
            }
        }
        try (var f = Files.newBufferedWriter(dir.resolve(name + ".svg"))) {
            f.write("""
                    <svg xmlns="http://www.w3.org/2000/svg" width="920" height="945" viewBox="0 0 920 945" role="img">
                    <title>Paired structural variants · %s</title>
                    <desc>GRCh38. Both axes follow genomic order. Counts refer to distinct tumors per direction.</desc>
                    <rect width="920" height="945" fill="#fff"/>
                    <g font-family="Arial, sans-serif" fill="#162f40">
                    <text x="86" y="40" font-size="13" font-weight="bold" letter-spacing="2" fill="#23636c">PAIRED BREAKPOINTS  /  GRCh38</text>
                    <text x="86" y="78" font-size="31" font-weight="bold">%s</text>
                    <text x="826" y="76" text-anchor="end" font-size="15">%d regions  ·  5 Mb</text>
                    <g transform="translate(86 130)">
                    <g transform="scale(%s)" shape-rendering="crispEdges">
                    """.formatted(title,title,size,Double.toString(step)));
            // A staircase preserves the full diagonal including each terminal bin.
            f.write("<path fill='" + (missing > 0 ? "#d3dade" : "#ffffff") + "' d='M0 0H" + size
                    + "v1h-1".repeat(size) + "Z'/>\n");
            f.write(cells.toString());
            f.write("</g><g fill='none' pointer-events='none'>\n");
            f.write(lines.toString());
            f.write("<path d='M0 740V0H740' stroke='#49616e'/></g>\n");
            f.write("<g font-size='12' text-anchor='middle'>" + labels + "</g>\n");
            f.write("<g transform='translate(435 465)'><text font-size='17' font-weight='bold'>Count by direction</text>\n");
            for (int i = 0; i < SCALE.length; i++)
                f.write("<rect x='" + (i*14) + "' y='17' width='14' height='16' fill='" + SCALE[i] + "'/>\n");
            f.write("""
                    <g font-size="14">
                    <text x="0" y="53">1</text><text x="132" y="53">10</text><text x="280" y="53" text-anchor="end">20+</text>
                    <text y="94">Positive pairs</text><text x="280" y="94" text-anchor="end">%d</text>
                    <text y="120">Unreported pairs</text><text x="280" y="120" text-anchor="end">%d</text>
                    <text y="146">Largest reported count</text><text x="280" y="146" text-anchor="end">%s</text>
                    <text y="192">White indicates zero.</text>
                    <text y="215">%s</text></g></g></g>
                    <text x="86" y="918" font-size="14" fill="#436279">%s · Both orientations can contribute to a pair. Hover over a colored tile for its exact count.</text>
                    </g></svg>
                    """.formatted(positive,missing,missing == size*(size+1)/2 ? "NA" : Integer.toString(peak),
                    missing > 0 ? "Gray indicates missing data." : "All pairs are represented.",
                    imported ? "Supplied counts" : "Computed from events"));
        }
    }
}
