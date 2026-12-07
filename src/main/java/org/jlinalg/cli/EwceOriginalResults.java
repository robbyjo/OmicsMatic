/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashSet;
import java.util.List;

final class EwceOriginalResults {
    private EwceOriginalResults() {}
    static int inspect(Path file,int level,String adjustment,List<String> warnings) throws IOException {
        if(!Files.isRegularFile(file)) throw new IOException("Original result table is absent");
        int rows=0, reportable=0, zero=0, undefined=0;
        var cells=new HashSet<String>();
        try(BufferedReader in=Files.newBufferedReader(file)) {
            String first=in.readLine();
            if(first==null) throw new IOException("Original EWCE result table is empty");
            var header=List.of(first.split("\t",-1));
            boolean expectAdjusted=!adjustment.equals("null");
            if(!header.containsAll(List.of("CellType","annotLevel","p","fold_change","sd_from_mean")) ||
                    header.contains("q")!=expectAdjusted)
                throw new IOException("Unexpected original EWCE result columns: "+first);
            String line;
            while((line=in.readLine())!=null) {
                String[] r=line.split("\t",-1);
                if(r.length!=header.size()) throw new IOException("Incomplete original EWCE result row");
                String cell=r[header.indexOf("CellType")];
                if(cell.isBlank() || !cells.add(cell) || !Integer.toString(level).equals(r[header.indexOf("annotLevel")]))
                    throw new IOException("Invalid cell identity or level in original EWCE results: "+cell);
                double p=number(r[header.indexOf("p")]);
                double q=header.contains("q")?number(r[header.indexOf("q")]):p;
                if((!Double.isNaN(p) && (p<0 || p>1)) || (!Double.isNaN(q) && (q<0 || q>1)))
                    throw new IOException("Original probability outside [0,1] for "+cell);
                if(Double.isFinite(p)) reportable++;
                if(p==0) zero++;
                double fold=number(r[header.indexOf("fold_change")]), sd=number(r[header.indexOf("sd_from_mean")]);
                if(!Double.isFinite(p) || !Double.isFinite(q) || !Double.isFinite(fold) || !Double.isFinite(sd)) undefined++;
                rows++;
            }
        }
        if(reportable==0) throw new IOException("Original bootstrap produced no reportable cell-type P values");
        if(zero>0) warnings.add("EWCE reported zero empirical P values for "+zero+" cell types. Zero means that no bootstrap draw reached the observed sum. Report the number of replicates when interpreting these results.");
        if(undefined>0) warnings.add("Original EWCE returned missing or infinite results for "+undefined+" cell types. Inspect null means, null variance and gene overlap in original/ewce.rds before interpreting these estimates.");
        return rows;
    }
    private static double number(String text) throws IOException {
        return switch(text) {
            case "NA","NaN" -> Double.NaN;
            case "Inf" -> Double.POSITIVE_INFINITY;
            case "-Inf" -> Double.NEGATIVE_INFINITY;
            default -> {
                try {yield Double.parseDouble(text);}catch(NumberFormatException e){throw new IOException("Invalid numeric EWCE field "+text,e);}
            }
        };
    }
}
