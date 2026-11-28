/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
 * The whitelist projection is adapted from STAR2.7.11b SequenceFuns.cpp and
 * ParametersSolo.cpp, Copyright (c) 2019 Alexander Dobin, MIT License.
 * The complete upstream notice is in org/jlinalg/sequence/starsolo/STAR-LICENSE.txt.
 */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;
import static org.jlinalg.cli.StarSoloIo.*;

/** Whole, losslessly staged original reads and a literal barcode/UMI ledger.
 * Source omissions, whitelist conversion and cell calling remain upstream decisions.
 */
final class StarSoloInputAudit {
    private StarSoloInputAudit() { }
    record StagedLane(Path cdna1,Path cdna2,Path barcode) { }
    record Staged(List<StagedLane> lanes,Path whitelist,Path junctions,Path vcf,long fragments,
                  Map<String,Object> summary,List<Map<String,Object>> artifacts,List<String> warnings) {
        Staged {lanes=List.copyOf(lanes);summary=Collections.unmodifiableMap(new LinkedHashMap<>(summary));artifacts=List.copyOf(artifacts);warnings=List.copyOf(warnings);}
    }
    record Projection(String barcode,int sourceStatus,boolean admitted,boolean canonical) { }
    record Whitelist(List<String> projected,long tokens,long noncanonical,long ignored,long duplicates) {
        Whitelist {projected=List.copyOf(projected);}
    }
    record Read(byte[] header,byte[] sequence,byte[] plus,byte[] quality,byte[] identifier) {
        Map<String,Object> map(){return Map.of("header_hex",hex(header),"sequence_hex",hex(sequence),"plus_hex",hex(plus),"quality_hex",hex(quality),"identifier_hex",hex(identifier));}
    }
    static Staged capture(StarSoloRequest.Request request,Path root,Budget budget,Runnable cancellation)throws IOException {
        return prepare(request,root,budget,cancellation,null);
    }
    static Staged recompute(StarSoloRequest.Request request,Path root,Budget budget,Runnable cancellation,Path savedBundle)throws IOException {
        return prepare(request,root,budget,cancellation,savedBundle);
    }
    private static Staged prepare(StarSoloRequest.Request request,Path root,Budget budget,Runnable cancellation,Path savedBundle)throws IOException {
        Path captured=Files.createDirectory(root.resolve("captured-inputs")),staged=Files.createDirectory(root.resolve("staged-inputs"));
        Path audit=Files.createDirectory(root.resolve("input-audit"));var artifacts=new ArrayList<Map<String,Object>>();var lanes=new ArrayList<StagedLane>();
        int number=0;for(var lane:request.lanes()){
            String prefix=String.format(Locale.ROOT,"lane-%05d",++number);
            Path one=captureStage(lane.cdna1(),prefix+"-cdna1.fastq",captured,staged,request.capacity(),budget,artifacts,cancellation,savedBundle);
            Path two=captureStage(lane.cdna2(),prefix+"-cdna2.fastq",captured,staged,request.capacity(),budget,artifacts,cancellation,savedBundle);
            Path barcode=captureStage(lane.barcode(),prefix+"-barcode.fastq",captured,staged,request.capacity(),budget,artifacts,cancellation,savedBundle);
            lanes.add(new StagedLane(one,two,barcode));
        }
        Path whitelist=captureStage(request.whitelist(),"whitelist.txt",captured,staged,request.capacity(),budget,artifacts,cancellation,savedBundle);
        Path junctions=captureStage(StarSoloRequest.nullableArtifact(request.scientific().get("junctions")),"junctions.tab",captured,staged,request.capacity(),budget,artifacts,cancellation,savedBundle);
        Path vcf=captureStage(StarSoloRequest.nullableArtifact(object(request.scientific().get("wasp")).get("vcf")),"variants.vcf",captured,staged,request.capacity(),budget,artifacts,cancellation,savedBundle);
        var warnings=new ArrayList<String>();var summary=new LinkedHashMap<String,Object>();
        long fragments=reads(lanes,request.geometry(),request.pairing(),audit.resolve("fragments.jsonl"),request.capacity(),budget,cancellation,summary);
        if(whitelist!=null){
            Whitelist result=whitelist(whitelist,request.geometry().cbLength(),request.whitelistPolicy(),audit.resolve("whitelist.jsonl"),request.capacity(),budget,cancellation);
            summary.put("whitelist",Map.of("original_tokens",result.tokens,"source_projected_barcodes",result.projected,"noncanonical_tokens",result.noncanonical,"source_ignored_tokens",result.ignored,"source_duplicate_projected_tokens",result.duplicates));
            if(result.noncanonical>0)warnings.add("UPSTREAM WHITELIST CONVERSION: all original bytes were passed unchanged. STAR2.7.11b can omit or coerce non-ACGT tokens, including partial-code conversion after a second invalid base. Inspect every literal token/source projection in input-audit/whitelist.jsonl; these projected identifiers do not validate the original barcodes.");
            if(result.duplicates>0)warnings.add("SOURCE WHITELIST DEDUPLICATION: original duplicate/projected-equivalent tokens remain captured; upstream sorts and collapses their barcode codes. Inspect the whitelist ledger before interpreting the matrix columns.");
        }else summary.put("whitelist",Map.of("mode","original-source-no-whitelist","inferred_whitelist_supplied",false));
        if(((Number)summary.get("insufficient_barcode_geometry_fragments")).longValue()>0)warnings.add("UNASSESSABLE BARCODE GEOMETRY: some complete original reads are too short for the explicit CB/UMI geometry. They were retained and passed unchanged; inspect the fragment ledger and source errors/omissions. No missing bases or reads were synthesized.");
        if(vcf!=null){summary.put("original_vcf",StarSoloAuxInputs.vcf(vcf,strings(object(request.scientific().get("wasp")).get("samples")).get(0),audit.resolve("variants.jsonl"),request.capacity(),budget,cancellation));warnings.add("ORIGINAL WASP VCF SCOPE: STAR2.7.11b reads only VCF column 10 and assumes its genotype is first in the sample value. The declared sample must match that original column. All original rows, fields and additional sample columns are retained unchanged; no sample-selection flag, column reordering or VCF subset is fabricated. Source-omitted genotypes/alleles and absent tags remain unassessable.");}
        if(junctions!=null)summary.put("original_junction_file",StarSoloAuxInputs.lines(junctions,audit.resolve("junctions.jsonl"),request.capacity(),budget,cancellation));
        summary.put("fragment_ledger",pinMap(pin(audit.resolve("fragments.jsonl"),request.capacity().workspaceBytes(),cancellation)));
        summary.put("original_fastq_bytes_normalized",false);summary.put("source_filter_or_deduplication_reimplemented",false);
        json(audit.resolve("SUMMARY.json"),summary,budget);json(audit.resolve("ARTIFACTS.json"),artifacts,budget);
        return new Staged(lanes,whitelist,junctions,vcf,fragments,summary,artifacts,warnings);
    }
    private static Path captureStage(StarSoloRequest.Artifact artifact,String name,Path captured,Path staged,
                                    StarSoloRequest.Capacity limits,Budget budget,List<Map<String,Object>> artifacts,Runnable cancellation,Path savedBundle)throws IOException {
        if(artifact==null)return null;Path original=captured.resolve(name+".original"),plain=staged.resolve(name);
        var source=savedBundle==null?artifact:new StarSoloRequest.Artifact(savedBundle.resolve("captured-inputs").resolve(name+".original").toString(),artifact.pin());
        Pin capturedPin=StarSoloIo.capture(source,original,limits,budget,cancellation),decoded=stage(original,plain,limits,budget,cancellation);
        var row=new LinkedHashMap<String,Object>();row.put("original",artifactMap(artifact));row.put("captured_member",budget.root.relativize(original).toString().replace('\\','/'));
        row.put("captured_pin",pinMap(capturedPin));row.put("staged_member",budget.root.relativize(plain).toString().replace('\\','/'));row.put("staged_pin",pinMap(decoded));
        artifacts.add(row);return plain;
    }
    static long reads(List<StagedLane> lanes,StarSoloRequest.Geometry geometry,String pairing,Path ledger,
                      StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation,Map<String,Object> summary)throws IOException {
        long total=0,shortGeometry=0,readBases=0;var laneRows=new ArrayList<Map<String,Object>>();
        try(var output=budget.output(ledger)){
            int number=0;for(var lane:lanes){
                long count=0;number++;
                try(var first=new Lines(lane.cdna1,limits.lineBytes(),limits.fileBytes(),cancellation);
                    var second=lane.cdna2==null?null:new Lines(lane.cdna2,limits.lineBytes(),limits.fileBytes(),cancellation);
                    var separate=lane.barcode==null?null:new Lines(lane.barcode,limits.lineBytes(),limits.fileBytes(),cancellation)){
                    for(;;){
                        Read one=read(first),two=second==null?null:read(second),barcode=separate==null?null:read(separate);
                        if(one==null){if(two!=null||barcode!=null)throw new IOException("Complete mate/barcode FASTQs have different record counts; no truncation to a common prefix");break;}
                        if(second!=null&&two==null||separate!=null&&barcode==null)throw new IOException("Complete mate/barcode FASTQs have different record counts; no read is dropped");
                        byte[] id=pairing(one.identifier,pairing);if(two!=null&&!Arrays.equals(id,pairing(two.identifier,pairing))||barcode!=null&&!Arrays.equals(id,pairing(barcode.identifier,pairing)))throw new IOException("Literal FASTQ mate/barcode identifiers disagree under the explicitly selected pairing rule");
                        total=Math.addExact(total,1);count=Math.addExact(count,1);if(total>limits.fragments())throw new IOException("Whole FASTQ fragment capacity exceeded; no source prefix admitted");
                        Read barcodeRead=geometry.barcodeMate()==0?barcode:geometry.barcodeMate()==1?one:two;
                        if(barcodeRead==null)throw new IOException("Explicit barcode layout has no corresponding complete original read");
                        byte[] cb=part(barcodeRead.sequence,geometry.cbStart(),geometry.cbLength()),umi=part(barcodeRead.sequence,geometry.umiStart(),geometry.umiLength());
                        if(cb==null||umi==null)shortGeometry++;
                        readBases=Math.addExact(readBases,one.sequence.length);if(two!=null)readBases=Math.addExact(readBases,two.sequence.length);
                        var row=new LinkedHashMap<String,Object>();row.put("lane",number);row.put("lane_fragment",count);row.put("fragment",total);row.put("cdna1",one.map());row.put("cdna2",two==null?null:two.map());row.put("separate_barcode_read",barcode==null?null:barcode.map());
                        row.put("cb_hex",cb==null?null:hex(cb));row.put("umi_hex",umi==null?null:hex(umi));row.put("geometry_status",cb==null||umi==null?"unassessable-short-original-read":"complete-original-bases");
                        jsonLine(output,row);
                    }
                }
                laneRows.add(Map.of("lane",number,"complete_fragments",count));
            }
        }
        summary.put("complete_fragments",total);summary.put("cdna_read_bases",readBases);summary.put("lanes",laneRows);summary.put("insufficient_barcode_geometry_fragments",shortGeometry);return total;
    }
    static Read read(Lines lines)throws IOException {
        byte[] header=lines.next();if(header==null)return null;
        byte[] sequence=lines.next(),plus=lines.next(),quality=lines.next();
        if(sequence==null||plus==null||quality==null)throw new IOException("Truncated original four-line FASTQ record; no missing line supplied");
        if(header.length<2||header[0]!='@'||plus.length==0||plus[0]!='+'||sequence.length!=quality.length)throw new IOException("Invalid original FASTQ header/plus or unequal sequence/quality lengths");
        for(byte b:header)if((b&255)<32&&b!=9||b==127)throw new IOException("Unrepresentable control byte in original FASTQ header");
        for(byte b:plus)if((b&255)<32&&b!=9||b==127)throw new IOException("Unrepresentable control byte in original FASTQ plus line");
        for(byte b:sequence)if("ACGTRYSWKMBDHVNacgtryswkmbdhvn".indexOf(b)<0)throw new IOException("Original FASTQ sequence is outside the declared DNA IUPAC alphabet; no replacement base supplied");
        for(byte b:quality)if(b<33||b>126)throw new IOException("Original FASTQ quality is outside Phred+33 printable encoding");
        int end=1;while(end<header.length&&header[end]!=32&&header[end]!=9)end++;
        if(end==1)throw new IOException("Empty literal original FASTQ first-token identifier");
        return new Read(header,sequence,plus,quality,Arrays.copyOfRange(header,1,end));
    }
    private static byte[] pairing(byte[] original,String rule)throws IOException {
        if(rule.equals("exact-token"))return original;
        if(!rule.equals("slash-mate"))throw new IOException("Unknown explicit FASTQ pairing rule");
        int n=original.length;return n>=3&&original[n-2]=='/'&&(original[n-1]=='1'||original[n-1]=='2')?Arrays.copyOf(original,n-2):original;
    }
    private static byte[] part(byte[] original,int start,int length){long end=(long)start-1+length;return end>original.length?null:Arrays.copyOfRange(original,start-1,(int)end);}

    /** Literal port of source convertNuclStrToInt64 plus ParametersSolo's boolean status check.
     * It deliberately retains the source's partial-code behavior for invalid tokens.
     */
    static Projection project(byte[] token,int length)throws IOException {
        if(token.length!=length||length<1||length>31)throw new IOException("Original whitelist token length differs from explicit source CB length; no trimming/padding");
        long code=0;int position=-1,status=-1;boolean canonical=true;
        for(int i=0;i<token.length;i++){
            int base=switch(token[i]){case 'A','a'->0;case 'C','c'->1;case 'G','g'->2;case 'T','t'->3;default->4;};
            if(base>3){canonical=false;if(position>=0){status=-2;break;}position=i;base=0;}
            code=(code<<2)+base;status=position;
        }
        char[] projected=new char[length];for(int i=length-1;i>=0;i--){projected[i]="ACGT".charAt((int)(code&3));code>>>=2;}
        return new Projection(new String(projected),status,status!=0,canonical);
    }
    static Whitelist whitelist(Path file,int cbLength,String policy,Path ledger,StarSoloRequest.Capacity limits,Budget budget,Runnable cancellation)throws IOException {
        if(!Set.of("canonical-ACGT-required","upstream-literal").contains(policy))throw new IOException("Unknown explicit original whitelist policy");
        State before=state(file,limits.fileBytes());var projected=new TreeSet<String>();long tokens=0,invalid=0,ignored=0,duplicates=0;
        try(var input=new BufferedInputStream(Files.newInputStream(file,LinkOption.NOFOLLOW_LINKS));var output=budget.output(ledger)){
            var token=new ByteArrayOutputStream();for(;;){
                cancellation.run();int value=input.read();boolean white=value==32||value>=9&&value<=13;
                if(value<0||white){
                    if(token.size()>0){
                        if(++tokens>limits.axisEntries())throw new IOException("Whole original whitelist token capacity exceeded");
                        byte[] original=token.toByteArray();Projection p=project(original,cbLength);token.reset();
                        if(!p.canonical)invalid++;if(!p.admitted)ignored++;boolean duplicate=p.admitted&&!projected.add(p.barcode);if(duplicate)duplicates++;
                        jsonLine(output,Map.of("token",tokens,"original_hex",hex(original),"source_conversion_status",p.sourceStatus,"source_admitted",p.admitted,"source_projection",p.barcode,"canonical_acgt",p.canonical,"duplicate_projected_code",duplicate));
                        if(!p.canonical&&policy.equals("canonical-ACGT-required"))throw new IOException("Original whitelist contains non-ACGT token under canonical-ACGT-required policy. Preserve its exact bytes; provide a separately justified valid whitelist or explicitly select upstream-literal to characterize the original source conversion. No token repaired or silently dropped.");
                    }
                    if(value<0)break;
                }else {if(token.size()>=limits.lineBytes())throw new IOException("Complete original whitelist token exceeds capacity");token.write(value);}
            }
        }
        before.verify(file);if(tokens==0||projected.isEmpty())throw new IOException("Original whitelist supplies no source-admitted barcode; no whitelist synthesized");
        return new Whitelist(new ArrayList<>(projected),tokens,invalid,ignored,duplicates);
    }
}
