/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Whole source SAM versus original mates, exact source DNA/quality/clip projections and verified original index. */
final class BwaMem2SamAudit {
    private BwaMem2SamAudit() { }
    record Settings(String group,String sample,String library,boolean softClipSupplementary) { }
    record Limits(long fileBytes,long decodedBytes,int lineBytes,long records) {Limits{if(fileBytes<1||decodedBytes<1||lineBytes<1||records<1)throw new IllegalArgumentException("Positive complete source SAM capacities required");}}
    record Op(int length,char code) { }
    record Tag(char type,String value) { }
    static Map<String,Object> audit(Path sam,Path one,Path two,Path prefix,BwaMem2Reference.Result reference,
            BwaMem2Fastq.Limits inputLimits,Limits limits,Settings settings,Runnable cancellation)throws IOException {
        var contigs=new LinkedHashMap<String,BwaMem2Reference.Contig>();for(var contig:reference.contigs())contigs.put(contig.name(),contig);
        long records=0,primary=0,mappedPrimary=0,unmappedPrimary=0,secondary=0,supplementary=0,proper=0,missingSecondarySequence=0,ambiguityTouched=0,mapqZero=0;
        var dictionary=new ArrayList<Map<String,Object>>();boolean body=false,seenGroup=false,seenProgram=false,expectSecond=false;BwaMem2Fastq.Read current=null;int currentMate=0;
        try(var reads=new BwaMem2Fastq.Inputs(one,two,inputLimits,cancellation);var lines=new BwaMem2Io.Lines(sam,limits.fileBytes(),limits.decodedBytes(),limits.lineBytes(),false,cancellation);var packed=new BwaMem2Reference.Packed(BwaMem2Reference.component(prefix,".pac"),inputLimits.fileBytes())){
            if(packed.bases!=reference.bases())throw new IOException("Verified original reference and source packed index population differ");
            byte[] raw;while((raw=lines.next())!=null){cancellation.run();String line=NextflowFiles.utf8(raw);String[] fields=line.split("\t",-1);
                if(!body&&line.startsWith("@")){
                    if(fields[0].equals("@CO"))continue;var values=header(fields);
                    switch(fields[0]){
                        case "@SQ"->{String name=values.get("SN");long length=number(values.get("LN"),1,Integer.MAX_VALUE);dictionary.add(Map.of("name",name==null?"":name,"length",length));}
                        case "@RG"->{if(seenGroup||!settings.group().equals(values.get("ID"))||!settings.sample().equals(values.get("SM"))||!"ILLUMINA".equals(values.get("PL"))||!Objects.equals(settings.library(),values.get("LB")))throw new IOException("Original source read group/sample/library differs");seenGroup=true;}
                        case "@PG"->{if(!"bwa-mem2".equals(values.get("PN"))||!"2.2.1".equals(values.get("VN")))throw new IOException("Original source program/version metadata differs from the pinned original banner contract");seenProgram=true;}
                        case "@HD"->{}default->throw new IOException("Unexpected original SAM header kind");
                    }
                    continue;
                }
                if(!body){checkDictionary(dictionary,reference);if(!seenGroup||!seenProgram)throw new IOException("Original SAM omitted required source program or explicit read group metadata");body=true;}
                if(++records>limits.records())throw new IOException("Complete source alignment record population exceeds capacity; no suffix discarded");
                if(fields.length<11||fields[0].isEmpty()||fields[0].length()>254||fields[0].chars().anyMatch(c->c<33||c>126||c=='@'))throw new IOException("Invalid original SAM mandatory fields/name; no name repaired");
                int flag=(int)number(fields[1],0,65535),mate=(flag&64)!=0?1:(flag&128)!=0?2:0;boolean isPrimary=(flag&(256|2048))==0;
                if((flag&1)==0&&(flag&(2|8|32|64|128))!=0||(flag&2)!=0&&(flag&(4|8))!=0)throw new IOException("Contradictory original source pairing/mapping flags");
                if(isPrimary){current=reads.next();if(current==null)throw new IOException("Source emitted extra primary records");currentMate=two==null?0:expectSecond?2:1;expectSecond=two!=null&&!expectSecond;primary++;}
                if(current==null||!fields[0].equals(current.sourceName())||mate!=currentMate||((flag&1)!=0)!=(two!=null)||(two!=null&&((flag&64)!=0)==((flag&128)!=0)))throw new IOException("Source SAM changed original read/mate identity, source order or duplicate multiplicity");
                if((flag&256)!=0)secondary++;if((flag&2048)!=0)supplementary++;
                if((flag&256)!=0&&(flag&2048)!=0)throw new IOException("Source record has contradictory secondary and supplementary status");
                long position=number(fields[3],0,Integer.MAX_VALUE);int mapq=(int)number(fields[4],0,255);number(fields[7],0,Integer.MAX_VALUE);number(fields[8],Integer.MIN_VALUE,Integer.MAX_VALUE);
                BwaMem2Reference.Contig contig=fields[2].equals("*")?null:contigs.get(fields[2]);if(!fields[2].equals("*")&&contig==null||contig==null&&position!=0||contig!=null&&(position<1||position>contig.length()))throw new IOException("Source SAM reference coordinate/name is outside the entire original dictionary");
                if(!fields[6].equals("*")&&!fields[6].equals("=")&&!contigs.containsKey(fields[6]))throw new IOException("Source SAM mate reference name differs from original dictionary");
                var tags=tags(fields);var rg=tags.get("RG");if(rg==null||rg.type()!='Z'||!settings.group().equals(rg.value()))throw new IOException("Source alignment lost or changed explicit read group");
                String sequence=current.projectedSequence(),quality=current.qualityText();if((flag&16)!=0){sequence=BwaMem2Nucleotides.reverseComplement(sequence);quality=new StringBuilder(quality).reverse().toString();}
                var cigar=cigar(fields[5]);int left=!cigar.isEmpty()&&cigar.get(0).code()=='H'?cigar.get(0).length():0,right=!cigar.isEmpty()&&cigar.get(cigar.size()-1).code()=='H'?cigar.get(cigar.size()-1).length():0;
                if((long)left+right>sequence.length()||isPrimary&&(left!=0||right!=0))throw new IOException("Original primary read was truncated or source clipping exceeds original query");
                String expectedSequence=sequence.substring(left,sequence.length()-right),expectedQuality=quality.substring(left,quality.length()-right);
                if(fields[9].equals("*")){if((flag&256)==0||!fields[10].equals("*"))throw new IOException("Original source omitted sequence/quality outside its secondary-record contract");missingSecondarySequence++;}
                else if(!fields[9].equals(expectedSequence)||!fields[10].equals(expectedQuality))throw new IOException("Original source sequence/quality differs from complete original query, strand and clipping");
                if((flag&4)!=0){if(!cigar.isEmpty())throw new IOException("Unmapped original source record unexpectedly reports an alignment CIGAR");if(isPrimary)unmappedPrimary++;continue;}
                if(contig==null||position<1||cigar.isEmpty())throw new IOException("Mapped source record omits original reference coordinate/CIGAR");
                if(isPrimary)mappedPrimary++;if(mapq==0)mapqZero++;if((flag&2)!=0)proper++;
                if(settings.softClipSupplementary()&&(flag&2048)!=0&&(left!=0||right!=0))throw new IOException("Source supplementary clipping differs from explicit -Y contract");
                int query=0;long cursor=position-1,edits=0,matched=0;var md=new StringBuilder();boolean touches=false;
                int ambiguity=firstAmbiguity(reference.ambiguities(),contig.offset()+cursor);
                for(int opIndex=0;opIndex<cigar.size();opIndex++){
                    Op op=cigar.get(opIndex);int length=op.length();char code=op.code();
                    if(code=='H'){if(opIndex!=0&&opIndex!=cigar.size()-1)throw new IOException("Internal hard clipping in original source CIGAR");continue;}
                    if(code=='S'||code=='I'){
                        if(code=='S'){boolean atLeft=true,atRight=true;for(int j=0;j<opIndex;j++)atLeft&=cigar.get(j).code()=='H';for(int j=opIndex+1;j<cigar.size();j++)atRight&=cigar.get(j).code()=='H';if(!atLeft&&!atRight)throw new IOException("Internal soft clipping in original source CIGAR");}
                        if(length>expectedSequence.length()-query)throw new IOException("Source CIGAR exceeds complete original query");query+=length;if(code=='I')edits+=length;continue;
                    }
                    if(length>contig.length()-cursor||cursor<0)throw new IOException("Source CIGAR crosses original contig boundary");
                    if(code!='D'&&length>expectedSequence.length()-query)throw new IOException("Source CIGAR exceeds original projected query");
                    if(code=='D'){md.append(matched).append('^');matched=0;edits+=length;}
                    for(int i=0;i<length;i++){
                        long global=contig.offset()+cursor;int base=packed.base(global);char referenceBase="ACGT".charAt(base);
                        while(ambiguity<reference.ambiguities().size()&&reference.ambiguities().get(ambiguity).offset()+reference.ambiguities().get(ambiguity).length()<=global)ambiguity++;
                        if(ambiguity<reference.ambiguities().size()&&reference.ambiguities().get(ambiguity).offset()<=global)touches=true;
                        if(code=='D')md.append(referenceBase);
                        else{boolean equal=expectedSequence.charAt(query++)==referenceBase;if(code=='='&&!equal||code=='X'&&equal)throw new IOException("Source CIGAR equality/mismatch operator contradicts complete original indexed sequence");if(equal)matched++;else{md.append(matched).append(referenceBase);matched=0;edits++;}}
                        cursor++;
                    }
                }
                md.append(matched);if(query!=expectedSequence.length()||cursor==position-1)throw new IOException("Source CIGAR omitted original query bases or every reference base");
                Tag nm=tags.get("NM"),sourceMd=tags.get("MD");if(nm==null||nm.type()!='i'||number(nm.value(),0,Integer.MAX_VALUE)!=edits||sourceMd==null||sourceMd.type()!='Z'||!sourceMd.value().equals(md.toString()))throw new IOException("Original source NM/MD contradicts every CIGAR base and complete original indexed reference");
                if(touches)ambiguityTouched++;
            }
            if(!body){checkDictionary(dictionary,reference);if(!seenGroup||!seenProgram)throw new IOException("Source SAM omits required headers");}
            if(expectSecond||reads.next()!=null||primary==0)throw new IOException("Source omitted complete original primary reads/mates; no prefix or empty analysis admitted");
            var result=new LinkedHashMap<String,Object>();result.putAll(reads.report());result.put("source_records",records);result.put("primary_records",primary);result.put("mapped_primary_records",mappedPrimary);result.put("unmapped_primary_records",unmappedPrimary);result.put("secondary_records",secondary);result.put("supplementary_records",supplementary);result.put("proper_pair_records",proper);result.put("mapped_mapq_zero_records",mapqZero);result.put("source_secondary_sequence_fields_unreported",missingSecondarySequence);result.put("alignments_touching_original_reference_ambiguity",ambiguityTouched);result.put("original_program_reported_version","2.2.1");result.put("all_original_mates_order_quality_strand_clips_CIGAR_NM_MD_checked",true);result.put("source_AS_XS_SA_MAPQ_retained_not_recomputed",true);result.put("biological_alignment_optimality_or_unique_mapping_proved",false);return Collections.unmodifiableMap(result);
        }
    }
    private static long number(String text,long minimum,long maximum)throws IOException {if(text==null||!text.matches("-?(0|[1-9][0-9]*)"))throw new IOException("Invalid original SAM integer");try{long n=Long.parseLong(text);if(n<minimum||n>maximum)throw new IOException("Original SAM integer outside format/coordinate range");return n;}catch(NumberFormatException invalid){throw new IOException("Original SAM integer capacity exceeded",invalid);}}
    private static Map<String,String> header(String[] fields)throws IOException {var map=new LinkedHashMap<String,String>();for(int i=1;i<fields.length;i++){int colon=fields[i].indexOf(':');if(colon!=2||map.putIfAbsent(fields[i].substring(0,colon),fields[i].substring(colon+1))!=null)throw new IOException("Invalid/duplicate original SAM header field");}return map;}
    private static Map<String,Tag> tags(String[] fields)throws IOException {var map=new LinkedHashMap<String,Tag>();for(int i=11;i<fields.length;i++){String value=fields[i];if(value.length()<5||value.charAt(2)!=':'||value.charAt(4)!=':'||!value.substring(0,2).matches("[A-Za-z][A-Za-z0-9]")||"AifZHB".indexOf(value.charAt(3))<0||map.putIfAbsent(value.substring(0,2),new Tag(value.charAt(3),value.substring(5)))!=null)throw new IOException("Invalid/duplicate original SAM tag; original fields retained without repair");}return map;}
    private static List<Op> cigar(String text)throws IOException {if(text.equals("*"))return List.of();var result=new ArrayList<Op>();int start=0;long length=0;for(int i=0;i<text.length();i++){char c=text.charAt(i);if(c>='0'&&c<='9'){if(i==start&&c=='0')throw new IOException("Zero/leading-zero source CIGAR operation");length=length*10+c-'0';if(length>Integer.MAX_VALUE)throw new IOException("Original source CIGAR operation exceeds coordinate range");}else{if(i==start||length<1||"MIDSH=X".indexOf(c)<0)throw new IOException("Unsupported/malformed original DNA CIGAR");result.add(new Op((int)length,c));start=i+1;length=0;}}if(start!=text.length()||result.isEmpty())throw new IOException("Incomplete original source CIGAR");return result;}
    private static void checkDictionary(List<Map<String,Object>> actual,BwaMem2Reference.Result expected)throws IOException {if(actual.size()!=expected.contigs().size())throw new IOException("Source SAM changed entire original reference dictionary population");for(int i=0;i<actual.size();i++){var c=expected.contigs().get(i);if(!c.name().equals(actual.get(i).get("name"))||((Number)actual.get(i).get("length")).longValue()!=c.length())throw new IOException("Source SAM changed original reference names/lengths/order");}}
    private static int firstAmbiguity(List<BwaMem2Reference.Ambiguity> rows,long position){int low=0,high=rows.size();while(low<high){int mid=(low+high)>>>1;var row=rows.get(mid);if(row.offset()+row.length()<=position)low=mid+1;else high=mid;}return low;}
}
