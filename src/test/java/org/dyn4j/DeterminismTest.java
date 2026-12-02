package org.dyn4j;

import static org.junit.Assert.assertEquals;
import static org.junit.Assert.assertFalse;
import static org.junit.Assert.assertTrue;

import java.io.BufferedReader;
import java.io.File;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.ArrayList;
import java.util.List;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import org.dyn4j.collision.CollisionItem;
import org.dyn4j.collision.broadphase.BruteForceBroadphase;
import org.dyn4j.collision.broadphase.CollisionItemAABBProducer;
import org.dyn4j.collision.broadphase.CollisionItemBroadphaseDetectorAdapter;
import org.dyn4j.collision.broadphase.CollisionItemBroadphaseFilter;
import org.dyn4j.collision.broadphase.DynamicAABBTree;
import org.dyn4j.collision.broadphase.Sap;
import org.dyn4j.collision.broadphase.StaticValueAABBExpansionMethod;
import org.dyn4j.dynamics.Body;
import org.dyn4j.dynamics.BodyFixture;
import org.dyn4j.dynamics.ContinuousDetectionMode;
import org.dyn4j.dynamics.joint.DistanceJoint;
import org.dyn4j.dynamics.joint.FrictionJoint;
import org.dyn4j.dynamics.joint.MotorJoint;
import org.dyn4j.dynamics.joint.PrismaticJoint;
import org.dyn4j.dynamics.joint.PulleyJoint;
import org.dyn4j.dynamics.joint.RevoluteJoint;
import org.dyn4j.dynamics.joint.WeldJoint;
import org.dyn4j.dynamics.joint.WheelJoint;
import org.dyn4j.geometry.Geometry;
import org.dyn4j.geometry.MassType;
import org.dyn4j.geometry.Ray;
import org.dyn4j.geometry.Rotation;
import org.dyn4j.geometry.Transform;
import org.dyn4j.geometry.Vector2;
import org.dyn4j.world.BroadphaseCollisionDataFilter;
import org.dyn4j.world.DetectFilter;
import org.dyn4j.world.World;
import org.dyn4j.world.result.ConvexCastResult;
import org.dyn4j.world.result.RaycastResult;
import org.junit.Test;

/**
 * Bit-determinism test suite for the retooled dyn4j engine.
 * <p>
 * Verifies that identical simulation setups produce bit-identical IEEE 754
 * {@code double} results ({@link Double#doubleToRawLongBits(double)}) across:
 * <ul>
 *   <li>Repeated runs with different object allocation histories / hash codes</li>
 *   <li>All broadphase implementations (DynamicAABBTree, SAP, BruteForce)</li>
 *   <li>Identical overlapping AABBs (proxy tie-breaking)</li>
 *   <li>Continuous collision detection (CCD / TOI)</li>
 *   <li>Multi-joint contraptions</li>
 *   <li>Raycast and convex-cast queries</li>
 *   <li>Separate JVM processes</li>
 * </ul>
 */
public class DeterminismTest {

	private static final long FNV_OFFSET_BASIS = 0xcbf29ce484222325L;
	private static final long FNV_PRIME = 0x100000001b3L;

	/**
	 * Allocates disposable objects (including dummy Body instances) to perturb
	 * identity hash codes and heap layout between simulation runs.
	 */
	private static void perturbAllocations(int count) {
		List<Object> sink = new ArrayList<Object>(count);
		for (int i = 0; i < count; i++) {
			Body dummy = new Body();
			dummy.addFixture(Geometry.createCircle(0.5));
			sink.add(dummy);
			sink.add(new Object());
		}
		// Prevent dead-code elimination
		if (sink.hashCode() == Integer.MIN_VALUE && sink.size() < 0) {
			throw new AssertionError();
		}
	}

	private static long mixLong(long hash, long value) {
		for (int i = 0; i < 8; i++) {
			hash ^= (value & 0xffL);
			hash *= FNV_PRIME;
			value >>>= 8;
		}
		return hash;
	}

	private static long mixDouble(long hash, double value) {
		return mixLong(hash, Double.doubleToRawLongBits(value));
	}

	/**
	 * Computes a bit-exact 64-bit FNV-1a digest of all bodies in the world.
	 */
	private static long hashWorldState(World<Body> world) {
		long h = FNV_OFFSET_BASIS;
		int count = world.getBodyCount();
		h = mixLong(h, count);
		for (int i = 0; i < count; i++) {
			Body b = world.getBody(i);
			Transform t = b.getTransform();
			Rotation r = t.getRotation();
			Vector2 v = b.getLinearVelocity();
			Vector2 f = b.getAccumulatedForce();
			h = mixDouble(h, t.getTranslationX());
			h = mixDouble(h, t.getTranslationY());
			h = mixDouble(h, r.getCost());
			h = mixDouble(h, r.getSint());
			h = mixDouble(h, v.x);
			h = mixDouble(h, v.y);
			h = mixDouble(h, b.getAngularVelocity());
			h = mixDouble(h, f.x);
			h = mixDouble(h, f.y);
			h = mixDouble(h, b.getAccumulatedTorque());
			h = mixLong(h, b.isAtRest() ? 1L : 0L);
		}
		return h;
	}

	private static void assertWorldsBitIdentical(String context, World<Body> expected, World<Body> actual) {
		assertEquals(context + ": body count", expected.getBodyCount(), actual.getBodyCount());
		for (int i = 0; i < expected.getBodyCount(); i++) {
			Body eb = expected.getBody(i);
			Body ab = actual.getBody(i);
			Transform et = eb.getTransform();
			Transform at = ab.getTransform();
			String prefix = context + " body[" + i + "]";

			assertEquals(prefix + " x bits",
					Double.doubleToRawLongBits(et.getTranslationX()),
					Double.doubleToRawLongBits(at.getTranslationX()));
			assertEquals(prefix + " y bits",
					Double.doubleToRawLongBits(et.getTranslationY()),
					Double.doubleToRawLongBits(at.getTranslationY()));
			assertEquals(prefix + " cos bits",
					Double.doubleToRawLongBits(et.getCost()),
					Double.doubleToRawLongBits(at.getCost()));
			assertEquals(prefix + " sin bits",
					Double.doubleToRawLongBits(et.getSint()),
					Double.doubleToRawLongBits(at.getSint()));
			assertEquals(prefix + " vx bits",
					Double.doubleToRawLongBits(eb.getLinearVelocity().x),
					Double.doubleToRawLongBits(ab.getLinearVelocity().x));
			assertEquals(prefix + " vy bits",
					Double.doubleToRawLongBits(eb.getLinearVelocity().y),
					Double.doubleToRawLongBits(ab.getLinearVelocity().y));
			assertEquals(prefix + " omega bits",
					Double.doubleToRawLongBits(eb.getAngularVelocity()),
					Double.doubleToRawLongBits(ab.getAngularVelocity()));
			assertEquals(prefix + " atRest", eb.isAtRest(), ab.isAtRest());
		}
	}

	private enum BroadphaseKind {
		DYNAMIC_AABB_TREE,
		SAP,
		BRUTE_FORCE
	}

	private static World<Body> createComplexScene(BroadphaseKind kind) {
		World<Body> world = new World<Body>();
		CollisionItemBroadphaseFilter<Body, BodyFixture> filter = new CollisionItemBroadphaseFilter<Body, BodyFixture>();
		CollisionItemAABBProducer<Body, BodyFixture> producer = new CollisionItemAABBProducer<Body, BodyFixture>();
		StaticValueAABBExpansionMethod<CollisionItem<Body, BodyFixture>> expansion =
				new StaticValueAABBExpansionMethod<CollisionItem<Body, BodyFixture>>(0.2);

		if (kind == BroadphaseKind.DYNAMIC_AABB_TREE) {
			world.setBroadphaseDetector(new CollisionItemBroadphaseDetectorAdapter<Body, BodyFixture>(
					new DynamicAABBTree<CollisionItem<Body, BodyFixture>>(filter, producer, expansion)));
		} else if (kind == BroadphaseKind.SAP) {
			world.setBroadphaseDetector(new CollisionItemBroadphaseDetectorAdapter<Body, BodyFixture>(
					new Sap<CollisionItem<Body, BodyFixture>>(filter, producer, expansion)));
		} else {
			world.setBroadphaseDetector(new CollisionItemBroadphaseDetectorAdapter<Body, BodyFixture>(
					new BruteForceBroadphase<CollisionItem<Body, BodyFixture>>(filter, producer)));
		}

		// Ground and sloped walls
		Body floor = new Body();
		floor.addFixture(Geometry.createRectangle(30.0, 1.0));
		floor.setMass(MassType.INFINITE);
		floor.translate(0.0, -5.0);
		world.addBody(floor);

		Body leftRamp = new Body();
		leftRamp.addFixture(Geometry.createRectangle(10.0, 0.5));
		leftRamp.setMass(MassType.INFINITE);
		leftRamp.rotate(StrictMath.toRadians(-22.5));
		leftRamp.translate(-6.0, 0.0);
		world.addBody(leftRamp);

		Body rightRamp = new Body();
		rightRamp.addFixture(Geometry.createRectangle(10.0, 0.5));
		rightRamp.setMass(MassType.INFINITE);
		rightRamp.rotate(StrictMath.toRadians(22.5));
		rightRamp.translate(6.0, 0.0);
		world.addBody(rightRamp);

		// Pyramid of boxes
		for (int row = 0; row < 5; row++) {
			int count = 5 - row;
			for (int col = 0; col < count; col++) {
				Body box = new Body();
				BodyFixture f = box.addFixture(Geometry.createSquare(0.95));
				f.setFriction(0.4);
				f.setRestitution(0.15);
				box.setMass(MassType.NORMAL);
				double x = (col - (count - 1) * 0.5) * 1.02;
				double y = -3.9 + row * 1.01;
				box.translate(x, y);
				world.addBody(box);
			}
		}

		// Mixed shapes dropped onto the ramps and pyramid
		for (int i = 0; i < 6; i++) {
			Body b = new Body();
			BodyFixture f;
			if (i % 3 == 0) {
				f = b.addFixture(Geometry.createCircle(0.45));
			} else if (i % 3 == 1) {
				f = b.addFixture(Geometry.createCapsule(1.1, 0.45));
			} else {
				f = b.addFixture(Geometry.createUnitCirclePolygon(5, 0.55));
			}
			f.setRestitution(0.35);
			f.setFriction(0.3);
			b.setMass(MassType.NORMAL);
			b.translate(-5.0 + i * 2.0, 4.5 + (i % 2) * 1.2);
			b.rotate(0.37 * i);
			b.setLinearVelocity((i - 2.5) * 1.1, -1.5);
			b.setAngularVelocity((i % 2 == 0 ? 1.0 : -1.0) * 2.5);
			world.addBody(b);
		}

		return world;
	}

	@Test
	public void complexSceneDynamicAABBTreeBitDeterministic() {
		runSceneDeterminismCheck(BroadphaseKind.DYNAMIC_AABB_TREE, 240);
	}

	@Test
	public void complexSceneSapBitDeterministic() {
		runSceneDeterminismCheck(BroadphaseKind.SAP, 240);
	}

	@Test
	public void complexSceneBruteForceBitDeterministic() {
		runSceneDeterminismCheck(BroadphaseKind.BRUTE_FORCE, 240);
	}

	private void runSceneDeterminismCheck(BroadphaseKind kind, int steps) {
		World<Body> worldA = createComplexScene(kind);
		perturbAllocations(257);
		World<Body> worldB = createComplexScene(kind);

		long initialHash = hashWorldState(worldA);
		assertEquals("Initial state hash mismatch", initialHash, hashWorldState(worldB));

		for (int s = 1; s <= steps; s++) {
			worldA.step(1);
			worldB.step(1);
			if (s % 40 == 0 || s == steps) {
				assertWorldsBitIdentical(kind + " step=" + s, worldA, worldB);
			}
		}

		// Sanity check that the simulation actually moved
		assertFalse("Simulation state should have evolved", initialHash == hashWorldState(worldA));
	}

	@Test
	public void sapIdenticalAABBsTieBreakingBitDeterministic() {
		World<Body> worldA = createIdenticalAabbSapScene();
		perturbAllocations(513);
		World<Body> worldB = createIdenticalAabbSapScene();

		for (int s = 1; s <= 120; s++) {
			worldA.step(1);
			worldB.step(1);
		}

		assertWorldsBitIdentical("SAP identical AABBs", worldA, worldB);
	}

	private static World<Body> createIdenticalAabbSapScene() {
		World<Body> world = new World<Body>();
		world.setBroadphaseDetector(new CollisionItemBroadphaseDetectorAdapter<Body, BodyFixture>(
				new Sap<CollisionItem<Body, BodyFixture>>(
						new CollisionItemBroadphaseFilter<Body, BodyFixture>(),
						new CollisionItemAABBProducer<Body, BodyFixture>(),
						new StaticValueAABBExpansionMethod<CollisionItem<Body, BodyFixture>>(0.2))));

		Body floor = new Body();
		floor.addFixture(Geometry.createRectangle(20.0, 1.0));
		floor.setMass(MassType.INFINITE);
		floor.translate(0.0, -3.0);
		world.addBody(floor);

		// Spawn 8 bodies at the exact same position so their AABBs are identical,
		// exercising AABBBroadphaseProxy.compareTo tie-breaking and Sap.update()
		for (int i = 0; i < 8; i++) {
			Body b = new Body();
			b.addFixture(Geometry.createSquare(1.0));
			b.setMass(MassType.NORMAL);
			b.translate(0.0, 1.0);
			world.addBody(b);
		}
		return world;
	}

	@Test
	public void ccdContinuousCollisionBitDeterministic() {
		World<Body> worldA = createCcdScene();
		perturbAllocations(409);
		World<Body> worldB = createCcdScene();

		for (int s = 1; s <= 120; s++) {
			worldA.step(1);
			worldB.step(1);
		}

		assertWorldsBitIdentical("CCD scene", worldA, worldB);
	}

	private static World<Body> createCcdScene() {
		World<Body> world = new World<Body>();
		world.getSettings().setContinuousDetectionMode(ContinuousDetectionMode.ALL);

		// Thin static wall
		Body wall = new Body();
		wall.addFixture(Geometry.createRectangle(0.1, 20.0));
		wall.setMass(MassType.INFINITE);
		wall.translate(5.0, 0.0);
		world.addBody(wall);

		// Multiple high-speed bullets aimed at the wall and at each other
		for (int i = 0; i < 10; i++) {
			Body bullet = new Body();
			BodyFixture f = bullet.addFixture(Geometry.createCircle(0.15));
			f.setRestitution(0.6);
			bullet.setMass(MassType.NORMAL);
			bullet.setBullet(true);
			bullet.translate(-4.0, -2.0 + i * 0.45);
			bullet.setLinearVelocity(120.0 + i * 5.0, (i - 4.5) * 3.0);
			world.addBody(bullet);
		}

		// Dynamic targets in front of the wall
		for (int i = 0; i < 5; i++) {
			Body target = new Body();
			target.addFixture(Geometry.createSquare(0.6));
			target.setMass(MassType.NORMAL);
			target.translate(3.0, -1.5 + i * 0.75);
			world.addBody(target);
		}

		return world;
	}

	@Test
	public void multiJointContraptionBitDeterministic() {
		World<Body> worldA = createJointScene();
		perturbAllocations(311);
		World<Body> worldB = createJointScene();

		for (int s = 1; s <= 240; s++) {
			worldA.step(1);
			worldB.step(1);
		}

		assertWorldsBitIdentical("Multi-joint scene", worldA, worldB);
	}

	private static World<Body> createJointScene() {
		World<Body> world = new World<Body>();

		Body anchor = new Body();
		anchor.addFixture(Geometry.createSquare(0.5));
		anchor.setMass(MassType.INFINITE);
		anchor.translate(0.0, 5.0);
		world.addBody(anchor);

		// Pendulum arm on a motorized revolute joint
		Body arm = new Body();
		arm.addFixture(Geometry.createRectangle(3.0, 0.3));
		arm.setMass(MassType.NORMAL);
		arm.translate(1.5, 5.0);
		world.addBody(arm);

		RevoluteJoint<Body> rev = new RevoluteJoint<Body>(anchor, arm, new Vector2(0.0, 5.0));
		rev.setMotorEnabled(true);
		rev.setMotorSpeed(2.0);
		rev.setMaximumMotorTorque(50.0);
		world.addJoint(rev);

		// Spring-damper distance joint hanging from the arm
		Body bob = new Body();
		bob.addFixture(Geometry.createCircle(0.5));
		bob.setMass(MassType.NORMAL);
		bob.translate(3.0, 2.5);
		world.addBody(bob);

		DistanceJoint<Body> dist = new DistanceJoint<Body>(arm, bob, new Vector2(3.0, 5.0), new Vector2(3.0, 2.5));
		dist.setSpringEnabled(true);
		dist.setSpringFrequency(3.0);
		dist.setSpringDampingRatio(0.25);
		world.addJoint(dist);

		// Welded extension
		Body tail = new Body();
		tail.addFixture(Geometry.createRectangle(1.0, 0.25));
		tail.setMass(MassType.NORMAL);
		tail.translate(3.8, 2.5);
		world.addBody(tail);

		WeldJoint<Body> weld = new WeldJoint<Body>(bob, tail, new Vector2(3.3, 2.5));
		world.addJoint(weld);

		// Prismatic slider
		Body slider = new Body();
		slider.addFixture(Geometry.createSquare(0.8));
		slider.setMass(MassType.NORMAL);
		slider.translate(-3.0, 3.0);
		world.addBody(slider);

		PrismaticJoint<Body> pris = new PrismaticJoint<Body>(anchor, slider, new Vector2(-3.0, 3.0), new Vector2(1.0, 0.2));
		pris.setLimits(-2.0, 2.0);
		pris.setLimitsEnabled(true);
		world.addJoint(pris);

		// Wheel joint
		Body wheel = new Body();
		wheel.addFixture(Geometry.createCircle(0.6));
		wheel.setMass(MassType.NORMAL);
		wheel.translate(-3.0, 1.5);
		world.addBody(wheel);

		WheelJoint<Body> wheelJoint = new WheelJoint<Body>(slider, wheel, new Vector2(-3.0, 1.5), new Vector2(0.0, 1.0));
		wheelJoint.setSpringEnabled(true);
		wheelJoint.setSpringFrequency(4.0);
		wheelJoint.setSpringDampingRatio(0.5);
		wheelJoint.setMotorEnabled(true);
		wheelJoint.setMotorSpeed(3.0);
		wheelJoint.setMaximumMotorTorque(20.0);
		world.addJoint(wheelJoint);

		// Pulley joint
		Body leftWeight = new Body();
		leftWeight.addFixture(Geometry.createSquare(0.6));
		leftWeight.setMass(MassType.NORMAL);
		leftWeight.translate(-6.0, 2.0);
		world.addBody(leftWeight);

		Body rightWeight = new Body();
		rightWeight.addFixture(Geometry.createSquare(0.8));
		rightWeight.setMass(MassType.NORMAL);
		rightWeight.translate(-4.5, 2.0);
		world.addBody(rightWeight);

		PulleyJoint<Body> pulley = new PulleyJoint<Body>(
				leftWeight, rightWeight,
				new Vector2(-6.0, 5.0), new Vector2(-4.5, 5.0),
				new Vector2(-6.0, 2.0), new Vector2(-4.5, 2.0));
		world.addJoint(pulley);

		// Friction and Motor joints
		Body puck = new Body();
		puck.addFixture(Geometry.createCircle(0.4));
		puck.setMass(MassType.NORMAL);
		puck.translate(0.0, -1.0);
		puck.setLinearVelocity(5.0, 2.0);
		world.addBody(puck);

		FrictionJoint<Body> friction = new FrictionJoint<Body>(anchor, puck, new Vector2(0.0, -1.0));
		friction.setMaximumForce(4.0);
		friction.setMaximumTorque(2.0);
		world.addJoint(friction);

		Body follower = new Body();
		follower.addFixture(Geometry.createSquare(0.5));
		follower.setMass(MassType.NORMAL);
		follower.translate(1.0, -1.0);
		world.addBody(follower);

		MotorJoint<Body> motor = new MotorJoint<Body>(puck, follower);
		motor.setLinearTarget(new Vector2(1.0, 0.0));
		motor.setAngularTarget(0.5);
		motor.setMaximumForce(15.0);
		motor.setMaximumTorque(5.0);
		world.addJoint(motor);

		return world;
	}

	@Test
	public void raycastAndConvexCastBitDeterministic() {
		World<Body> worldA = createComplexScene(BroadphaseKind.DYNAMIC_AABB_TREE);
		perturbAllocations(199);
		World<Body> worldB = createComplexScene(BroadphaseKind.DYNAMIC_AABB_TREE);

		for (int s = 0; s < 30; s++) {
			worldA.step(1);
			worldB.step(1);
		}

		Ray ray = new Ray(new Vector2(-10.0, -2.0), new Vector2(1.0, 0.15).getNormalized());
		DetectFilter<Body, BodyFixture> filter = new DetectFilter<Body, BodyFixture>(true, true, null);

		List<RaycastResult<Body, BodyFixture>> hitsA = worldA.raycast(ray, 30.0, filter);
		List<RaycastResult<Body, BodyFixture>> hitsB = worldB.raycast(ray, 30.0, filter);

		assertTrue("Expected raycast hits", hitsA.size() > 0);
		assertEquals("Raycast hit count", hitsA.size(), hitsB.size());
		for (int i = 0; i < hitsA.size(); i++) {
			RaycastResult<Body, BodyFixture> ra = hitsA.get(i);
			RaycastResult<Body, BodyFixture> rb = hitsB.get(i);
			assertEquals("Raycast body index", worldA.getBodies().indexOf(ra.getBody()), worldB.getBodies().indexOf(rb.getBody()));
			assertEquals("Raycast distance bits",
					Double.doubleToRawLongBits(ra.getRaycast().getDistance()),
					Double.doubleToRawLongBits(rb.getRaycast().getDistance()));
			assertEquals("Raycast point.x bits",
					Double.doubleToRawLongBits(ra.getRaycast().getPoint().x),
					Double.doubleToRawLongBits(rb.getRaycast().getPoint().x));
			assertEquals("Raycast point.y bits",
					Double.doubleToRawLongBits(ra.getRaycast().getPoint().y),
					Double.doubleToRawLongBits(rb.getRaycast().getPoint().y));
			assertEquals("Raycast normal.x bits",
					Double.doubleToRawLongBits(ra.getRaycast().getNormal().x),
					Double.doubleToRawLongBits(rb.getRaycast().getNormal().x));
			assertEquals("Raycast normal.y bits",
					Double.doubleToRawLongBits(ra.getRaycast().getNormal().y),
					Double.doubleToRawLongBits(rb.getRaycast().getNormal().y));
		}

		Transform start = new Transform();
		start.translate(-8.0, -1.0);
		Vector2 deltaPos = new Vector2(16.0, -1.0);
		List<ConvexCastResult<Body, BodyFixture>> castA = worldA.convexCast(Geometry.createCircle(0.35), start, deltaPos, 1.2, filter);
		List<ConvexCastResult<Body, BodyFixture>> castB = worldB.convexCast(Geometry.createCircle(0.35), start, deltaPos, 1.2, filter);

		assertTrue("Expected convexCast hits", castA.size() > 0);
		assertEquals("ConvexCast hit count", castA.size(), castB.size());
		for (int i = 0; i < castA.size(); i++) {
			ConvexCastResult<Body, BodyFixture> ca = castA.get(i);
			ConvexCastResult<Body, BodyFixture> cb = castB.get(i);
			assertEquals("ConvexCast body index", worldA.getBodies().indexOf(ca.getBody()), worldB.getBodies().indexOf(cb.getBody()));
			assertEquals("ConvexCast toi bits",
					Double.doubleToRawLongBits(ca.getTimeOfImpact().getTime()),
					Double.doubleToRawLongBits(cb.getTimeOfImpact().getTime()));
		}
	}

	/**
	 * Computes a combined bit-exact digest across all determinism scenarios.
	 * Invoked both in-process and in fresh child JVMs.
	 */
	private static long computeFullSuiteDigest() {
		long h = FNV_OFFSET_BASIS;

		for (BroadphaseKind kind : BroadphaseKind.values()) {
			World<Body> w = createComplexScene(kind);
			for (int s = 0; s < 120; s++) {
				w.step(1);
			}
			h = mixLong(h, hashWorldState(w));
		}

		World<Body> sapTie = createIdenticalAabbSapScene();
		for (int s = 0; s < 80; s++) {
			sapTie.step(1);
		}
		h = mixLong(h, hashWorldState(sapTie));

		World<Body> ccd = createCcdScene();
		for (int s = 0; s < 80; s++) {
			ccd.step(1);
		}
		h = mixLong(h, hashWorldState(ccd));

		World<Body> joints = createJointScene();
		for (int s = 0; s < 120; s++) {
			joints.step(1);
		}
		h = mixLong(h, hashWorldState(joints));

		return h;
	}

	/**
	 * Entry point used by {@link #crossJvmProcessBitDeterministic()} to run the
	 * full determinism digest in a fresh JVM process.
	 */
	public static void main(String[] args) {
		if (args.length > 0) {
			perturbAllocations(Integer.parseInt(args[0]));
		}
		System.out.println(Long.toHexString(computeFullSuiteDigest()));
	}

	@Test
	public void crossJvmProcessBitDeterministic() throws Exception {
		String inProcessDigest = Long.toHexString(computeFullSuiteDigest());
		String child1Digest = runChildJvmDigest("0");
		String child2Digest = runChildJvmDigest("733");

		assertEquals("Child JVM #1 digest mismatch", inProcessDigest, child1Digest);
		assertEquals("Child JVM #2 digest mismatch", inProcessDigest, child2Digest);
	}

	private static String runChildJvmDigest(String perturbCount) throws IOException, InterruptedException {
		String javaBin = Paths.get(System.getProperty("java.home"), "bin", "java").toString();
		String classpath = System.getProperty("java.class.path");

		ProcessBuilder pb = new ProcessBuilder(
				javaBin,
				"-cp", classpath,
				DeterminismTest.class.getName(),
				perturbCount);
		pb.redirectErrorStream(true);
		Process proc = pb.start();

		String lastLine = null;
		StringBuilder allOutput = new StringBuilder();
		try (BufferedReader reader = new BufferedReader(new InputStreamReader(proc.getInputStream(), StandardCharsets.UTF_8))) {
			String line;
			while ((line = reader.readLine()) != null) {
				allOutput.append(line).append('\n');
				if (!line.trim().isEmpty()) {
					lastLine = line.trim();
				}
			}
		}
		int exit = proc.waitFor();
		assertEquals("Child JVM exited abnormally:\n" + allOutput, 0, exit);
		return lastLine;
	}

	/**
	 * Source-level guardrail ensuring no non-strict {@code java.lang.Math} calls
	 * or host-delegated {@code StrictMath} transcendental calls are reintroduced
	 * into {@code src/main/java/org/dyn4j}.
	 */
	@Test
	public void noNonStrictMathInDyn4jSources() throws IOException {
		Path dyn4jRoot = Paths.get("src", "main", "java", "org", "dyn4j");
		if (!Files.isDirectory(dyn4jRoot)) {
			return;
		}

		Pattern commentOrString = Pattern.compile("//[^\\n]*|/\\*[\\s\\S]*?\\*/|\"(?:\\\\.|[^\"\\\\])*\"|'(?:\\\\.|[^'\\\\])*'");
		Pattern nonStrictMath = Pattern.compile("\\b(?<!Strict)Math\\.");
		Pattern hostTranscendental = Pattern.compile("\\bStrictMath\\.(sin|cos|tan|asin|acos|atan|atan2|cbrt|log|log10|log1p|exp|expm1|pow|sinh|cosh|tanh|hypot)\\b");
		List<String> violations = new ArrayList<String>();

		Files.walk(dyn4jRoot)
				.filter(p -> p.toString().endsWith(".java"))
				.forEach(p -> {
					try {
						String content = new String(Files.readAllBytes(p), StandardCharsets.UTF_8);
						String codeOnly = commentOrString.matcher(content).replaceAll(" ");
						if (nonStrictMath.matcher(codeOnly).find()) {
							violations.add("Math.* in " + p);
						}
						if (hostTranscendental.matcher(codeOnly).find()) {
							violations.add("StrictMath.<transcendental> in " + p);
						}
					} catch (IOException e) {
						throw new RuntimeException(e);
					}
				});

		assertTrue("Found non-deterministic math calls: " + violations, violations.isEmpty());
	}
}
