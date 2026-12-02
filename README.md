# dyn4j (Bit-Deterministic Fork)

A bit-deterministic fork of [dyn4j](https://github.com/dyn4j/dyn4j) 6.0.0.
Currently alpha, I wouldn't rely on this. Requires Java 17 or later/

## Changes

- `java.lang.Math` -> `java.lang.StrictMath`
- non-deterministic `HashMap` iteration orders in `AbstractPhysicsWorld.solveTOI` & `Sap.nodes`) -> `LinkedHashMap`.
- replaced `item.hashCode() - o.item.hashCode()` tie-breaking in `AABBBroadphaseProxy.compareTo` with a `long` ID.
- includes `org.dyn4j.DeterminismTest`
