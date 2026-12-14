# ANNIEEventTreeMaker

ANNIEEventTreeMaker

## Data

Describe any data formats ANNIEEventTreeMaker creates, destroys, changes, or analyzes. E.G.

**RawLAPPDData** `map<Geometry, vector<Waveform<double>>>`
* Takes this data from the `ANNIEEvent` store and finds the number of peaks

### MC truth of the tank hits
`MCHitStore` (default `MCHits`) is the MC hit store behind `hitT`, `hitPE` and the truth branches below; `WaveformMCHits` are the PMTWaveformSim pulses found by PhaseIIADCHitFinder (`BuildWaveformMCHits 1`). The ancestry comes from the hits' `DirectParents` and the ANNIEalgorithms helpers. Track IDs are WCSim track IDs; -5 means none or not traced.

`DirectParent_MCHit_fill 1`, one entry per hit, keyed by `DirectParent_PMTID` and `DirectParent_HitTime`:
* `DirectParent_TrackIDs`, `DirectParent_PDGs`: the particles that emitted the hit's photons (-1 dark noise, -2 not saved by WCSim; PDG -999 for those), first non-noise one first. The ancestry starts from that one.
* `DirectParent_IsDarknoise`: 1 if every photon is dark noise.
* `DirectParent_NeutronAncestor{TrackID,PDG,Class}`: nearest neutron in the ancestry. Class 0 dark noise, 1 primary neutron, 2/3/4 neutron made by a proton/neutron/other particle, -5 no neutron. `DirectParent_NeutronParent{TrackID,PDG}`: that neutron's parent.
* `DirectParent_ImmediateAncestor{TrackID,PDG,Class}`: nearest ancestor that is not an electron or positron. Class 0 dark noise, 1 neutron, 2 muon, 3 charged pion, 4 proton, 5 photon, 6 kaon, 7 electron/positron (only e+/e- in the ancestry), 8 other, -5 not traced.
* `DirectParent_RootAncestor{TrackID,PDG}`: last particle of the ancestry.
* `DirectParent_Lineage{TrackID,PDG}`: the ancestry, nearest first, all hits one after another; `DirectParent_LineageDepth` entries per hit. `DirectParent_LineageStatus`: 1 reaches a primary, 0 stops at a particle WCSim did not save, -1 loops, -5 dark noise or no parents.

`MCHitLineage_fill 1`: `hitLineage{TrackID,PDG,Depth,Status}` and `hitIsDarknoise`, the same ancestry aligned with `hitT`.

`WaveformTruth_fill 1` (needs `MCHitStore WaveformMCHits`): `hitTruePE` and `hitNTrueMCHits`, the summed p.e. and number of the true MCHits in each waveform hit, and the event totals `trueMCHit{N,PE}` (simulated MCHits), `trueMCHit{NInNoPulse,PEInNoPulse}` (in no found pulse) and `trueMCHitNNotSimulated`.


## Configuration

Describe any configuration variables for ANNIEEventTreeMaker.

```
param1 value1
param2 value2
```
