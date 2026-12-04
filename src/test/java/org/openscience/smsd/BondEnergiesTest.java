/*
 * Copyright (c) 2018-2026. BioInception Labs Pvt. Ltd.
 */
package org.openscience.smsd;

import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CyclicBarrier;
import java.util.concurrent.Executors;
import java.util.concurrent.Future;
import java.util.concurrent.TimeUnit;
import org.junit.Test;
import org.openscience.cdk.interfaces.IBond.Order;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertSame;

public class BondEnergiesTest {
    @Test
    public void concurrentReadersShareTheCompleteEnergyTable() throws Exception {
        int readers = 16;
        CyclicBarrier barrier = new CyclicBarrier(readers);
        var executor = Executors.newFixedThreadPool(readers, Thread.ofPlatform().daemon().factory());
        try {
            List<Future<BondEnergies>> lookups = new ArrayList<>(readers);
            for (int reader = 0; reader < readers; reader++) {
                lookups.add(executor.submit(() -> {
                    barrier.await(10, TimeUnit.SECONDS);
                    BondEnergies energies = BondEnergies.getInstance();
                    assertEquals(459, energies.getEnergies("O", "H", Order.SINGLE));
                    assertEquals(835, energies.getEnergies("C", "C", Order.TRIPLE));
                    return energies;
                }));
            }

            BondEnergies first = lookups.get(0).get(10, TimeUnit.SECONDS);
            for (Future<BondEnergies> lookup : lookups) {
                assertSame(first, lookup.get(10, TimeUnit.SECONDS));
            }
        } finally {
            executor.shutdownNow();
        }
    }
}
