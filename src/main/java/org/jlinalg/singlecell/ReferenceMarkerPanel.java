/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.singlecell;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.Reader;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/** Literal reference marker tables and exact gene-set membership, without alias repair or enrichment. */
public final class ReferenceMarkerPanel {
    public static final String HEADER="reference\tannotation_level\tsource_heading\tsource_label\texpanded_label\tontology_label\tontology_url\tmarker_rank\tgene";
    public record Marker(String reference,String annotationLevel,String sourceHeading,String sourceLabel,
                         String expandedLabel,String ontologyLabel,String ontologyUrl,int rank,String gene) { }
    public record Membership(Marker marker,boolean present) { }
    private final List<Marker> markers;
    private ReferenceMarkerPanel(List<Marker> markers){this.markers=List.copyOf(markers);}
    public List<Marker> markers(){return markers;}
    /** Read all rows in source order. Each contiguous class has consecutive ranks starting at1. */
    public static ReferenceMarkerPanel read(Reader source)throws IOException {
        var reader=source instanceof BufferedReader buffered?buffered:new BufferedReader(source);
        if(!HEADER.equals(reader.readLine()))throw new IOException("Complete literal marker-table header required");
        var markers=new ArrayList<Marker>();var groups=new HashSet<List<String>>();List<String> previous=List.of();int rank=0;
        for(String line;(line=reader.readLine())!=null;) {
            String[] row=line.split("\t",-1);
            if(row.length!=9||markers.size()>=100000)throw new IOException("Complete nine-field table within100000-row capacity required");
            for(int i=0;i<row.length;i++)if(row[i].indexOf('\0')>=0||row[i].indexOf('\r')>=0
                    ||(Set.of(0,1,2,3,7,8).contains(i)&&row[i].isEmpty()))throw new IOException("Invalid literal marker field");
            var group=List.of(row[0],row[1],row[2],row[3]);
            if(!group.equals(previous)) {
                if(!groups.add(group))throw new IOException("A completed source class reappears out of order");
                previous=group;rank=0;
            }
            int actual;
            try{actual=Integer.parseInt(row[7]);}catch(NumberFormatException invalid){throw new IOException("Positive consecutive literal marker rank required",invalid);}
            if(actual!=++rank)throw new IOException("Missing/duplicate/out-of-order source marker rank");
            markers.add(new Marker(row[0],row[1],row[2],row[3],row[4],row[5],row[6],actual,row[8]));
        }
        if(markers.isEmpty())throw new IOException("Complete nonempty source marker panel required");
        return new ReferenceMarkerPanel(markers);
    }
    /** Return every row in the selected reference/level, including nonmatches and repeated genes. */
    public List<Membership> membership(Set<String> genes,String reference,String annotationLevel) {
        if(genes==null||genes.stream().anyMatch(x->x==null||x.isEmpty()))throw new IllegalArgumentException("Literal nonempty gene identifiers required");
        var result=new ArrayList<Membership>();
        for(Marker marker:markers)if(marker.reference().equals(reference)&&marker.annotationLevel().equals(annotationLevel))
            result.add(new Membership(marker,genes.contains(marker.gene())));
        if(result.isEmpty())throw new IllegalArgumentException("Requested literal reference/annotation level is absent");
        return List.copyOf(result);
    }
}
