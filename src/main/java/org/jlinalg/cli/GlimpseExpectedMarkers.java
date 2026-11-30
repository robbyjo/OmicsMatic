/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

/** Bounded exact-allele occurrence join; no allele flips, normalization or discarded suffix. */
final class GlimpseExpectedMarkers {
    private GlimpseExpectedMarkers() { }
    private record Key(String reference,String alternate) { }
    record Result(GlimpseMarkers.Store expected,long referenceRows,long matchedTargetOccurrences,long referenceOnlyRows,long targetOnlyRows) { }
    static Result build(GlimpseMarkers.Store reference,GlimpseMarkers.Store target,boolean imputeReferenceOnly,
                        Path output,GlimpseRequest.Limits limits,Runnable check)throws IOException {
        try(var ref=reference.open(check);var tar=target==null?null:target.open(check);var writer=new GlimpseMarkers.Writer(output,limits,check)) {
            GlimpseMarkers.Marker next=tar==null?null:tar.next();var bucket=new HashMap<Key,Long>();int position=-1;long matched=0,referenceOnly=0,seen=0;
            for(GlimpseMarkers.Marker row;(row=ref.next())!=null;) {
                check.run();seen++;
                if(position!=row.position()) {
                    bucket.clear();position=row.position();long memory=0;
                    while(next!=null&&next.position()<position)next=tar.next();
                    while(next!=null&&next.position()==position) {
                        Key key=new Key(next.reference(),next.alternate());
                        if(!bucket.containsKey(key))memory+=256+4L*(key.reference.length()+key.alternate.length());
                        if(memory>limits.retainedBytes()/3||memory>Runtime.getRuntime().maxMemory()/6)throw new IOException("Complete target allele-coordinate bucket exceeds retained capacity; no occurrence prefix admitted");
                        bucket.merge(key,1L,Math::addExact);next=tar.next();
                    }
                }
                Key key=new Key(row.reference(),row.alternate());long available=bucket.getOrDefault(key,0L);boolean present=available>0;
                // The original synchronized reader consumes matching occurrences
                // before its monomorphic-site filter; discarded references cannot
                // lend their target occurrence to a later duplicate record.
                if(present) { matched++;if(available==1)bucket.remove(key);else bucket.put(key,available-1); }
                else referenceOnly++;
                if(row.sourceEligible()&&(target==null||imputeReferenceOnly||present))writer.row(new GlimpseMarkers.Marker(row.position(),row.reference(),row.alternate(),true));
            }
            ref.finish();if(tar!=null) { while(tar.next()!=null) { check.run(); }tar.finish(); }
            var expected=writer.finish();return new Result(expected,seen,matched,referenceOnly,target==null?0:target.records()-matched);
        } catch(ArithmeticException overflow) { throw new IOException("Complete original allele occurrence join capacity overflow",overflow); }
    }
}
