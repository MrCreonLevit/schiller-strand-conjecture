import * as THREE from '../vendor/three/three.module.min.js';
import { OrbitControls } from '../vendor/three/jsm/controls/OrbitControls.js';
import { RoomEnvironment } from '../vendor/three/jsm/environments/RoomEnvironment.js';

const RADIAL_SEGMENTS = 24;
const TWO_PI = Math.PI * 2.0;

function decodeBase64Int16(b64, scale) {
  const bin = atob(b64);
  const bytes = new Uint8Array(bin.length);
  for (let i = 0; i < bin.length; i++) {
    bytes[i] = bin.charCodeAt(i);
  }
  const int16 = new Int16Array(bytes.buffer, bytes.byteOffset, bytes.byteLength >> 1);
  const out = new Float32Array(int16.length);
  for (let i = 0; i < int16.length; i++) {
    out[i] = int16[i] * scale;
  }
  return out;
}

class PreallocatedTubeMesh {
  constructor(pointCount, radialSegments, radius, material) {
    this.pointCount = pointCount;
    this.radialSegments = radialSegments;
    this.radius = radius;

    this.centerline = new Float32Array(pointCount * 3);
    this.tangents = new Float32Array(pointCount * 3);
    this.normals = new Float32Array(pointCount * 3);
    this.binormals = new Float32Array(pointCount * 3);

    this.cosTable = new Float32Array(radialSegments);
    this.sinTable = new Float32Array(radialSegments);
    for (let j = 0; j < radialSegments; j++) {
      const a = (j / radialSegments) * TWO_PI;
      this.cosTable[j] = Math.cos(a);
      this.sinTable[j] = Math.sin(a);
    }

    const vertCount = pointCount * radialSegments;
    this.positions = new Float32Array(vertCount * 3);
    this.vertNormals = new Float32Array(vertCount * 3);

    const triCount = (pointCount - 1) * radialSegments * 2;
    const indices = new Uint16Array(triCount * 3);
    let ptr = 0;
    for (let i = 0; i < pointCount - 1; i++) {
      const rowA = i * radialSegments;
      const rowB = (i + 1) * radialSegments;
      for (let j = 0; j < radialSegments; j++) {
        const jNext = (j + 1) % radialSegments;
        const a = rowA + j;
        const b = rowA + jNext;
        const c = rowB + jNext;
        const d = rowB + j;
        indices[ptr++] = a;
        indices[ptr++] = b;
        indices[ptr++] = c;
        indices[ptr++] = a;
        indices[ptr++] = c;
        indices[ptr++] = d;
      }
    }

    this.geometry = new THREE.BufferGeometry();
    const posAttr = new THREE.BufferAttribute(this.positions, 3);
    posAttr.setUsage(THREE.DynamicDrawUsage);
    const normAttr = new THREE.BufferAttribute(this.vertNormals, 3);
    normAttr.setUsage(THREE.DynamicDrawUsage);

    this.geometry.setAttribute('position', posAttr);
    this.geometry.setAttribute('normal', normAttr);
    this.geometry.setIndex(new THREE.BufferAttribute(indices, 1));
    this.geometry.boundingSphere = new THREE.Sphere(new THREE.Vector3(0, 0, 0), 40.0);

    this.mesh = new THREE.Mesh(this.geometry, material);
    this.mesh.frustumCulled = false;
  }

  updateFromCenterline() {
    const P = this.pointCount;
    const R = this.radialSegments;
    const pts = this.centerline;
    const tangs = this.tangents;
    const norms = this.normals;
    const binorms = this.binormals;

    // Central-difference unit tangents
    for (let i = 0; i < P; i++) {
      const i0 = i === 0 ? 0 : i - 1;
      const i1 = i === P - 1 ? P - 1 : i + 1;
      const o = i * 3;
      const o0 = i0 * 3;
      const o1 = i1 * 3;
      let tx = pts[o1] - pts[o0];
      let ty = pts[o1 + 1] - pts[o0 + 1];
      let tz = pts[o1 + 2] - pts[o0 + 2];
      const len = Math.hypot(tx, ty, tz) || 1e-12;
      tangs[o] = tx / len;
      tangs[o + 1] = ty / len;
      tangs[o + 2] = tz / len;
    }

    // Initial Bishop frame normal perpendicular to T[0] using fixed world reference
    const t0x = tangs[0], t0y = tangs[1], t0z = tangs[2];
    const refX = Math.abs(t0y) < 0.85 ? 0 : 1;
    const refY = Math.abs(t0y) < 0.85 ? 1 : 0;
    const refZ = 0;
    let n0x = refY * t0z - refZ * t0y;
    let n0y = refZ * t0x - refX * t0z;
    let n0z = refX * t0y - refY * t0x;
    const n0Len = Math.hypot(n0x, n0y, n0z) || 1e-12;
    n0x /= n0Len;
    n0y /= n0Len;
    n0z /= n0Len;
    norms[0] = n0x;
    norms[1] = n0y;
    norms[2] = n0z;
    binorms[0] = t0y * n0z - t0z * n0y;
    binorms[1] = t0z * n0x - t0x * n0z;
    binorms[2] = t0x * n0y - t0y * n0x;

    // Parallel-transport (Bishop) frame propagation along centerline
    for (let i = 1; i < P; i++) {
      const po = (i - 1) * 3;
      const co = i * 3;
      const tpx = tangs[po], tpy = tangs[po + 1], tpz = tangs[po + 2];
      const tcx = tangs[co], tcy = tangs[co + 1], tcz = tangs[co + 2];

      let ax = tpy * tcz - tpz * tcy;
      let ay = tpz * tcx - tpx * tcz;
      let az = tpx * tcy - tpy * tcx;
      const sinA = Math.hypot(ax, ay, az);
      const cosA = Math.max(-1, Math.min(1, tpx * tcx + tpy * tcy + tpz * tcz));

      let nx = norms[po], ny = norms[po + 1], nz = norms[po + 2];
      if (sinA > 1e-8) {
        const inv = 1.0 / sinA;
        const kx = ax * inv, ky = ay * inv, kz = az * inv;
        const kDotN = kx * nx + ky * ny + kz * nz;
        const kCrossNx = ky * nz - kz * ny;
        const kCrossNy = kz * nx - kx * nz;
        const kCrossNz = kx * ny - ky * nx;
        const oneMinusCos = 1.0 - cosA;
        nx = nx * cosA + kCrossNx * sinA + kx * kDotN * oneMinusCos;
        ny = ny * cosA + kCrossNy * sinA + ky * kDotN * oneMinusCos;
        nz = nz * cosA + kCrossNz * sinA + kz * kDotN * oneMinusCos;
      }

      // Re-orthogonalize against T[i]
      const dotT = nx * tcx + ny * tcy + nz * tcz;
      nx -= dotT * tcx;
      ny -= dotT * tcy;
      nz -= dotT * tcz;
      const nLen = Math.hypot(nx, ny, nz) || 1e-12;
      nx /= nLen;
      ny /= nLen;
      nz /= nLen;

      norms[co] = nx;
      norms[co + 1] = ny;
      norms[co + 2] = nz;
      binorms[co] = tcy * nz - tcz * ny;
      binorms[co + 1] = tcz * nx - tcx * nz;
      binorms[co + 2] = tcx * ny - tcy * nx;
    }

    // Fill preallocated vertex position and normal buffers
    const pos = this.positions;
    const vNorm = this.vertNormals;
    const rad = this.radius;
    const cosT = this.cosTable;
    const sinT = this.sinTable;

    for (let i = 0; i < P; i++) {
      const co = i * 3;
      const cx = pts[co], cy = pts[co + 1], cz = pts[co + 2];
      const nx = norms[co], ny = norms[co + 1], nz = norms[co + 2];
      const bx = binorms[co], by = binorms[co + 1], bz = binorms[co + 2];

      let vBase = i * R * 3;
      for (let j = 0; j < R; j++) {
        const ca = cosT[j];
        const sa = sinT[j];
        const rnx = ca * nx + sa * bx;
        const rny = ca * ny + sa * by;
        const rnz = ca * nz + sa * bz;

        vNorm[vBase] = rnx;
        vNorm[vBase + 1] = rny;
        vNorm[vBase + 2] = rnz;

        pos[vBase] = cx + rad * rnx;
        pos[vBase + 1] = cy + rad * rny;
        pos[vBase + 2] = cz + rad * rnz;
        vBase += 3;
      }
    }

    this.geometry.attributes.position.needsUpdate = true;
    this.geometry.attributes.normal.needsUpdate = true;
  }

  dispose() {
    this.geometry.dispose();
  }
}

export class BeltTrickViewer {
  constructor(canvas, dataset, options = {}) {
    this.canvas = canvas;
    this.dataset = dataset;
    this.onFrameUpdate = options.onFrameUpdate || null;

    this.K = dataset.frameCount;
    this.S = dataset.strandCount;
    this.P = dataset.pointsPerStrand;
    this.strandStride = this.P * 3;
    this.frameStride = this.S * this.strandStride;

    this.decodedFrames = decodeBase64Int16(dataset.framesInt16Base64, dataset.scale);

    // Playback state
    this.playing = true;
    this.phase = 0.0; // normalized [0, 1)
    this.speed = 1.0;
    this.reversed = false;
    this.cycleDurationSec = dataset.cycles > 1 ? 10.0 : 8.0;
    this.highlightedStrand = null; // null or 0..2
    this.strandVisible = [true, true, true];
    this.showSphere = true;

    // Camera transition state
    this.camAnim = null;

    this._initRenderer();
    this._initScene();
    this._initStrands();
    this._initStage();
    this._initResize();

    this.setCameraPreset(dataset.scene?.defaultPreset || 'hero', false);
    this.applyPhase(0.0);

    this._lastTs = performance.now();
    this._rafId = 0;
    this._tick = this._tick.bind(this);
    this._rafId = requestAnimationFrame(this._tick);
  }

  _initRenderer() {
    this.renderer = new THREE.WebGLRenderer({
      canvas: this.canvas,
      antialias: true,
      alpha: false,
      powerPreference: 'high-performance',
    });
    this.renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
    this.renderer.setSize(this.canvas.clientWidth || window.innerWidth, this.canvas.clientHeight || window.innerHeight, false);
    this.renderer.outputColorSpace = THREE.SRGBColorSpace;
    this.renderer.toneMapping = THREE.ACESFilmicToneMapping;
    this.renderer.toneMappingExposure = 1.12;
  }

  _initScene() {
    this.scene = new THREE.Scene();
    this.scene.background = new THREE.Color(0x060a12);
    this.scene.fog = new THREE.FogExp2(0x060a12, 0.0052);

    const pmrem = new THREE.PMREMGenerator(this.renderer);
    const roomEnv = new RoomEnvironment();
    this.envTarget = pmrem.fromScene(roomEnv, 0.04);
    this.scene.environment = this.envTarget.texture;
    roomEnv.dispose();
    pmrem.dispose();

    const width = this.canvas.clientWidth || window.innerWidth;
    const height = this.canvas.clientHeight || window.innerHeight;
    this.camera = new THREE.PerspectiveCamera(38, width / Math.max(1, height), 0.25, 350);

    this.controls = new OrbitControls(this.camera, this.canvas);
    this.controls.enableDamping = true;
    this.controls.dampingFactor = 0.065;
    this.controls.rotateSpeed = 0.78;
    this.controls.zoomSpeed = 0.9;
    this.controls.panSpeed = 0.75;
    this.controls.minDistance = 8.0;
    this.controls.maxDistance = 120.0;
    this.controls.addEventListener('start', () => {
      this.camAnim = null;
    });

    // Studio key, cool rim, and soft bottom fill lights
    const hemi = new THREE.HemisphereLight(0xa8c8ff, 0x0b1220, 0.42);
    this.scene.add(hemi);

    const keyLight = new THREE.DirectionalLight(0xfff5e8, 2.35);
    keyLight.position.set(-26, 34, 30);
    this.scene.add(keyLight);

    const rimLight = new THREE.DirectionalLight(0x74b9ff, 1.85);
    rimLight.position.set(20, 22, -32);
    this.scene.add(rimLight);

    const fillLight = new THREE.DirectionalLight(0xb8d0ff, 0.75);
    fillLight.position.set(28, -10, 24);
    this.scene.add(fillLight);
  }

  _initStrands() {
    this.strandMaterials = this.dataset.strands.map((st) => {
      return new THREE.MeshPhysicalMaterial({
        color: new THREE.Color(st.color),
        emissive: new THREE.Color(st.emissive || '#000000'),
        emissiveIntensity: 0.22,
        metalness: 0.28,
        roughness: 0.22,
        clearcoat: 0.65,
        clearcoatRoughness: 0.14,
        envMapIntensity: 1.35,
        transparent: false,
        opacity: 1.0,
      });
    });

    this.tubes = [];
    for (let s = 0; s < this.S; s++) {
      const tube = new PreallocatedTubeMesh(
        this.P,
        RADIAL_SEGMENTS,
        this.dataset.tubeRadius,
        this.strandMaterials[s]
      );
      this.scene.add(tube.mesh);
      this.tubes.push(tube);
    }
  }

  _initStage() {
    const R = this.dataset.sphereRadius || 14.0;
    const floorY = this.dataset.scene?.floorY ?? -16.8;

    // Subtle dark studio stage floor + polar grid rings
    const floorGeom = new THREE.CircleGeometry(75, 72);
    floorGeom.rotateX(-Math.PI / 2);
    const floorMat = new THREE.MeshStandardMaterial({
      color: 0x090e19,
      roughness: 0.85,
      metalness: 0.1,
    });
    const floorMesh = new THREE.Mesh(floorGeom, floorMat);
    floorMesh.position.y = floorY - 0.05;
    this.scene.add(floorMesh);

    const polarGrid = new THREE.PolarGridHelper(28, 12, 6, 96, 0x243b61, 0x16253f);
    polarGrid.position.y = floorY;
    polarGrid.material.transparent = true;
    polarGrid.material.opacity = 0.52;
    this.scene.add(polarGrid);

    // Translucent outer tether-anchor boundary sphere + equator ring
    this.sphereGroup = new THREE.Group();
    const sphereGeom = new THREE.SphereGeometry(R, 64, 40);
    const sphereMat = new THREE.MeshPhysicalMaterial({
      color: 0x5d9cff,
      transparent: true,
      opacity: 0.09,
      roughness: 0.14,
      metalness: 0.05,
      clearcoat: 1.0,
      clearcoatRoughness: 0.1,
      depthWrite: false,
      side: THREE.FrontSide,
    });
    const sphereMesh = new THREE.Mesh(sphereGeom, sphereMat);
    this.sphereGroup.add(sphereMesh);

    const eqGeom = new THREE.TorusGeometry(R + 0.04, 0.055, 16, 128);
    eqGeom.rotateX(Math.PI / 2);
    const eqMat = new THREE.MeshStandardMaterial({
      color: 0x568ce0,
      emissive: 0x2b559c,
      emissiveIntensity: 0.65,
      roughness: 0.35,
      metalness: 0.4,
    });
    this.sphereGroup.add(new THREE.Mesh(eqGeom, eqMat));
    this.scene.add(this.sphereGroup);

    // 6 octahedral metallic anchor pins & strand-colored collars
    const metalMat = new THREE.MeshStandardMaterial({
      color: 0xc5cedb,
      metalness: 0.9,
      roughness: 0.24,
    });
    const pinGeo = new THREE.CylinderGeometry(0.46, 0.46, 1.15, 24);
    const collarGeo = new THREE.TorusGeometry(0.56, 0.13, 14, 28);
    const capGeo = new THREE.SphereGeometry(0.49, 20, 14);
    const upVec = new THREE.Vector3(0, 1, 0);

    this.anchorsGroup = new THREE.Group();
    this.dataset.anchors.forEach((posArr, idx) => {
      const pos = new THREE.Vector3(posArr[0], posArr[1], posArr[2]);
      const outDir = pos.clone().normalize();
      const quat = new THREE.Quaternion().setFromUnitVectors(upVec, outDir);
      const collarMat = this.strandMaterials[Math.floor(idx / 2)];

      const pin = new THREE.Mesh(pinGeo, metalMat);
      pin.position.copy(pos).addScaledVector(outDir, 0.35);
      pin.quaternion.copy(quat);
      this.anchorsGroup.add(pin);

      const collar = new THREE.Mesh(collarGeo, collarMat);
      collar.position.copy(pos);
      collar.quaternion.copy(new THREE.Quaternion().setFromUnitVectors(new THREE.Vector3(0, 0, 1), outDir));
      this.anchorsGroup.add(collar);

      const cap = new THREE.Mesh(capGeo, collarMat);
      cap.position.copy(pos);
      this.anchorsGroup.add(cap);
    });
    this.scene.add(this.anchorsGroup);

    // Top spin-axis pole marker & rotating phase needle (for stationary 4π mode)
    if (this.dataset.scene?.showTopSpinDial) {
      const poleMat = metalMat;
      const poleGeo = new THREE.CylinderGeometry(0.08, 0.08, 1.8, 16);
      for (const sgn of [-1, 1]) {
        const pole = new THREE.Mesh(poleGeo, poleMat);
        pole.position.set(0, sgn * (R + 0.9), 0);
        this.scene.add(pole);
      }

      const dialRingGeo = new THREE.TorusGeometry(2.7, 0.055, 14, 96);
      dialRingGeo.rotateX(Math.PI / 2);
      const dialRing = new THREE.Mesh(dialRingGeo, eqMat);
      dialRing.position.set(0, R + 1.45, 0);
      this.scene.add(dialRing);

      this.phaseNeedle = new THREE.Group();
      this.phaseNeedle.position.set(0, R + 1.45, 0);
      const needleMat = new THREE.MeshStandardMaterial({
        color: 0xf6c445,
        emissive: 0xd99b1e,
        emissiveIntensity: 0.75,
        metalness: 0.6,
        roughness: 0.2,
      });
      const shaft = new THREE.Mesh(new THREE.CylinderGeometry(0.13, 0.13, 1.85, 16), needleMat);
      shaft.rotation.z = -Math.PI / 2;
      shaft.position.x = 0.92;
      this.phaseNeedle.add(shaft);

      const head = new THREE.Mesh(new THREE.ConeGeometry(0.36, 0.85, 20), needleMat);
      head.rotation.z = -Math.PI / 2;
      head.position.x = 2.15;
      this.phaseNeedle.add(head);

      const hub = new THREE.Mesh(new THREE.SphereGeometry(0.24, 16, 12), poleMat);
      this.phaseNeedle.add(hub);

      this.scene.add(this.phaseNeedle);
    }
  }

  _initResize() {
    this._onResize = () => {
      const w = this.canvas.clientWidth || window.innerWidth;
      const h = this.canvas.clientHeight || window.innerHeight;
      this.camera.aspect = w / Math.max(1, h);
      this.camera.updateProjectionMatrix();
      this.renderer.setSize(w, h, false);
    };
    window.addEventListener('resize', this._onResize);
  }

  applyPhase(u) {
    const K = this.K;
    const wrapped = this.dataset.periodic
      ? ((u % 1.0) + 1.0) % 1.0
      : Math.max(0.0, Math.min(1.0, u));
    this.phase = wrapped;

    const f = this.dataset.periodic ? wrapped * K : wrapped * (K - 1);
    const k1 = Math.floor(f);
    const t = f - k1;

    let k0, k1Idx, k2, k3;
    if (this.dataset.periodic) {
      k1Idx = k1 % K;
      k0 = (k1Idx - 1 + K) % K;
      k2 = (k1Idx + 1) % K;
      k3 = (k1Idx + 2) % K;
    } else {
      k1Idx = Math.min(K - 1, Math.max(0, k1));
      k0 = Math.max(0, k1Idx - 1);
      k2 = Math.min(K - 1, k1Idx + 1);
      k3 = Math.min(K - 1, k1Idx + 2);
    }

    const t2 = t * t;
    const t3 = t2 * t;
    const w0 = -0.5 * t + t2 - 0.5 * t3;
    const w1 = 1.0 - 2.5 * t2 + 1.5 * t3;
    const w2 = 0.5 * t + 2.0 * t2 - 1.5 * t3;
    const w3 = -0.5 * t2 + 0.5 * t3;

    const src = this.decodedFrames;
    const fStride = this.frameStride;
    const sStride = this.strandStride;

    for (let s = 0; s < this.S; s++) {
      const tube = this.tubes[s];
      const dst = tube.centerline;
      const o0 = k0 * fStride + s * sStride;
      const o1 = k1Idx * fStride + s * sStride;
      const o2 = k2 * fStride + s * sStride;
      const o3 = k3 * fStride + s * sStride;

      for (let i = 0; i < sStride; i++) {
        dst[i] = w0 * src[o0 + i] + w1 * src[o1 + i] + w2 * src[o2 + i] + w3 * src[o3 + i];
      }
      tube.updateFromCenterline();
    }

    if (this.phaseNeedle) {
      const totalRad = (this.dataset.totalAngleDeg * Math.PI) / 180.0;
      this.phaseNeedle.rotation.y = totalRad * wrapped;
    }

    if (this.onFrameUpdate) {
      this.onFrameUpdate(this.getPhaseTelemetry());
    }
  }

  getPhaseTelemetry() {
    const thetaDeg = this.phase * this.dataset.totalAngleDeg;
    const thetaRad = (thetaDeg * Math.PI) / 180.0;
    const spinorSign = Math.cos(0.5 * thetaRad);
    return {
      phase: this.phase,
      thetaDeg,
      thetaRad,
      spinorSign,
      thetaPi: thetaDeg / 180.0,
    };
  }

  setPlaying(flag) {
    this.playing = Boolean(flag);
  }

  setSpeed(mult) {
    this.speed = mult;
  }

  setReversed(flag) {
    this.reversed = Boolean(flag);
  }

  setSphereVisible(flag) {
    this.showSphere = Boolean(flag);
    this.sphereGroup.visible = this.showSphere;
  }

  setStrandVisible(index, visible) {
    this.strandVisible[index] = Boolean(visible);
    this.tubes[index].mesh.visible = this.strandVisible[index];
  }

  setHighlightedStrand(indexOrNull) {
    this.highlightedStrand = indexOrNull;
    for (let s = 0; s < this.S; s++) {
      const mat = this.strandMaterials[s];
      if (indexOrNull === null) {
        mat.transparent = false;
        mat.opacity = 1.0;
        mat.emissiveIntensity = 0.22;
      } else if (s === indexOrNull) {
        mat.transparent = false;
        mat.opacity = 1.0;
        mat.emissiveIntensity = 0.45;
      } else {
        mat.transparent = true;
        mat.opacity = 0.22;
        mat.emissiveIntensity = 0.05;
      }
      mat.needsUpdate = true;
    }
  }

  setCameraPreset(name, animate = true) {
    const presets = this.dataset.scene?.presets;
    if (!presets || !presets[name]) return;
    const p = presets[name];
    const targetPos = new THREE.Vector3(p.pos[0], p.pos[1], p.pos[2]);
    const targetLook = new THREE.Vector3(p.target[0], p.target[1], p.target[2]);

    if (!animate) {
      this.camAnim = null;
      this.camera.position.copy(targetPos);
      this.controls.target.copy(targetLook);
      this.controls.update();
      return;
    }

    this.camAnim = {
      startPos: this.camera.position.clone(),
      startTarget: this.controls.target.clone(),
      endPos: targetPos,
      endTarget: targetLook,
      progress: 0.0,
      duration: 0.55,
    };
  }

  _tick(now) {
    this._rafId = requestAnimationFrame(this._tick);
    const dt = Math.min(0.1, Math.max(0.0, (now - this._lastTs) / 1000.0));
    this._lastTs = now;

    if (this.playing) {
      const dir = this.reversed ? -1.0 : 1.0;
      const du = (dt * this.speed * dir) / this.cycleDurationSec;
      this.applyPhase(this.phase + du);
    }

    if (this.camAnim) {
      this.camAnim.progress += dt / this.camAnim.duration;
      const t = Math.min(1.0, this.camAnim.progress);
      const ease = t * t * (3.0 - 2.0 * t);
      this.camera.position.lerpVectors(this.camAnim.startPos, this.camAnim.endPos, ease);
      this.controls.target.lerpVectors(this.camAnim.startTarget, this.camAnim.endTarget, ease);
      if (t >= 1.0) {
        this.camAnim = null;
      }
    }

    this.controls.update();
    this.renderer.render(this.scene, this.camera);
  }

  dispose() {
    cancelAnimationFrame(this._rafId);
    window.removeEventListener('resize', this._onResize);
    this.controls.dispose();
    this.tubes.forEach((t) => t.dispose());
    this.strandMaterials.forEach((m) => m.dispose());
    this.envTarget?.dispose();
    this.renderer.dispose();
  }
}
