/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;

/** Streams each track into an offline, self-contained locus viewer. */
final class WashuStateView implements AutoCloseable {
    private static final Gson JSON=new Gson();
    private final BufferedWriter writer;
    private final String tail;
    private boolean first=true;

    WashuStateView(Path dest,String genome,List<WashuRegion.Locus> loci,List<WashuRegion.Locus> markers) throws IOException {
        String template;
        try(var resource=getClass().getResourceAsStream("/org/jlinalg/washu/states.html")) {
            if(resource==null) throw new IOException("The packaged state viewer template is missing");
            template=new String(resource.readAllBytes(),StandardCharsets.UTF_8);
        }
        String anchor="<!--STATE_DATA-->";
        int split=template.indexOf(anchor);
        if(split<0) throw new IOException("Invalid state viewer template");
        tail=template.substring(split+anchor.length());
        writer=Files.newBufferedWriter(dest);
        writer.write(template.substring(0,split));
        writer.write("{\"genome\":");JSON.toJson(genome,writer);
        writer.write(",\"loci\":");JSON.toJson(loci,writer);
        writer.write(",\"markers\":");JSON.toJson(markers,writer);
        writer.write(",\"tracks\":[");
    }

    void track(String name,List<List<WashuStates.Hit>> hits) throws IOException {
        if(!first) writer.write(',');
        first=false;
        writer.write("{\"name\":"); JSON.toJson(name,writer);
        writer.write(",\"hits\":");JSON.toJson(hits,writer);writer.write('}');
    }

    public void close() throws IOException {
        try { writer.write("]}");writer.write(tail); } finally { writer.close(); }
    }
}