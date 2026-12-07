/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.w3c.dom.Element;
import org.w3c.dom.Node;
import org.jlinalg.phylogeny.NewickTree;

final class Beast2Outputs {
    private Beast2Outputs() {}

    static Map<String,Object> inspect(Path file,Beast2Model.LogFile logger,long chain) throws IOException {
        if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS) || Files.size(file)==0)
            throw new IOException("BEAST did not produce a complete "+logger.path()+"; see runtime.log");
        long expected=chain/logger.every()+1;
        try(var input=Files.newBufferedReader(file)) {
            for(String line;(line=input.readLine())!=null;) {
                line=line.strip();
                if(line.equalsIgnoreCase("#NEXUS")) return inspectTrees(file,logger,expected);
                if(line.isEmpty() || line.startsWith("#")) continue;
                String[] header=line.split("\\t");
                if(header.length<2 || !header[0].equalsIgnoreCase("Sample"))
                    throw new IOException("Expected a BEAST scalar trace or NEXUS tree set in "+logger.path());
                int posteriorIndex=-1;
                for(int j=1;j<header.length;j++) if(header[j].equals("posterior")) posteriorIndex=j;
                long records=0,nonfinite=0;
                for(String row;(row=input.readLine())!=null;) {
                    if(row.isBlank() || row.startsWith("#")) continue;
                    String[] values=row.strip().split("\\t",-1);
                    if(values.length!=header.length) throw new IOException("Trace row width differs from header in "+logger.path());
                    verifySample(values[0],records,logger);
                    for(int j=1;j<values.length;j++) {
                        if(values[j].isBlank()) throw new IOException("Missing trace value for "+header[j]+" in "+logger.path());
                        if(j==posteriorIndex) {
                            try {
                                if(!Double.isFinite(Double.parseDouble(values[j]))) throw new NumberFormatException();
                            } catch(NumberFormatException bad) { throw new IOException("Invalid or nonfinite sampled posterior in "+logger.path()); }
                        }
                        if(Set.of("NaN","Infinity","-Infinity","Inf","-Inf").contains(values[j])) {
                            nonfinite++;
                        }
                    }
                    records++;
                }
                if(records!=expected) throw new IOException("Incomplete trace "+logger.path()+": expected "+expected+" records and found "+records);
                return Map.of("path","logs/"+logger.path(),"kind","trace","records",records,"log_every",logger.every(),
                    "first_state",0,"last_state",(records-1)*logger.every(),"columns",header.length-1,"nonfinite_auxiliary_values",nonfinite);
            }
        }
        throw new IOException("No scalar or tree samples in "+logger.path());
    }

    private static void verifySample(String token,long index,Beast2Model.LogFile logger) throws IOException {
        try {
            if(Long.parseLong(token)!=Math.multiplyExact(index,(long)logger.every())) throw new NumberFormatException();
        } catch(ArithmeticException|NumberFormatException e) {
            throw new IOException("Unexpected or missing sample at record "+(index+1)+" of "+logger.path());
        }
    }

    private static Map<String,Object> inspectTrees(Path file,Beast2Model.LogFile logger,long expected) throws IOException {
        Set<String> taxa=new HashSet<>();
        int records=TreeAnnotatorNativeTrees.visit(file,(ordinal,name,newick,translation)->{
            if(!name.startsWith("STATE_")) throw new IOException("Missing original tree STATE identifier in "+logger.path());
            verifySample(name.substring(6),ordinal-1L,logger);
            Set<String> tips=NewickTree.parse(newick).taxa();
            if(tips.size()<2) throw new IOException("Sampled tree has fewer than two taxa");
            if(!translation.isEmpty() && !translation.keySet().containsAll(tips)) throw new IOException("Unmapped taxon in NEXUS translation");
            if(ordinal==1) taxa.addAll(tips);
            else if(!taxa.equals(tips)) throw new IOException("Taxon set changes within "+logger.path());
        });
        if(records!=expected) throw new IOException("Incomplete sampled trees in "+logger.path()+": expected "+expected+" and found "+records);
        // The tree reader accepts a final TREE even if the engine failed while closing its enclosing block.
        String last="";
        try(var input=Files.newBufferedReader(file)) {
            for(String row;(row=input.readLine())!=null;) if(!row.isBlank()) last=row.strip();
        }
        if(!last.equalsIgnoreCase("end;") && !last.equalsIgnoreCase("endblock;"))
            throw new IOException("NEXUS trees block was not closed in "+logger.path());
        return Map.of("path","logs/"+logger.path(),"kind","trees","records",records,"log_every",logger.every(),
                "first_state",0,"last_state",(records-1L)*logger.every(),"taxa",taxa.size());
    }

    static void checkpoint(Path file,long chain) throws Exception {
        if(!Files.isRegularFile(file,LinkOption.NOFOLLOW_LINKS)) throw new IOException("Missing final BEAST state checkpoint");
        var root=Beast2Model.document(file).getDocumentElement();
        if(!root.getTagName().equals("itsabeastystatewerein") || !Long.toString(chain).equals(root.getAttribute("sample")))
            throw new IOException("BEAST checkpoint does not contain the final MCMC state "+chain);
        var ids=new HashSet<String>();
        for(Node n=root.getFirstChild();n!=null;n=n.getNextSibling()) if(n instanceof Element e) {
            String id=e.getAttribute("id");
            if(!e.getTagName().equals("statenode") || id.isBlank() || !ids.add(id) || e.getTextContent().isBlank())
                throw new IOException("Invalid state node in the BEAST checkpoint");
        }
        if(ids.isEmpty()) throw new IOException("BEAST checkpoint contains no state nodes");
    }
}
