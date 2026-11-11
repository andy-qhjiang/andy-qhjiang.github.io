// Interactive OBJ/MTL viewer for the kirigami notes.
// Loaded as an ES module from a post; three.js and its addons come from a
// pinned CDN version declared by the import map in the post.

import * as THREE from "three";
import { OrbitControls } from "three/addons/controls/OrbitControls.js";
import { OBJLoader } from "three/addons/loaders/OBJLoader.js";
import { MTLLoader } from "three/addons/loaders/MTLLoader.js";

const VIEWER_SELECTOR = "[data-kirigami-viewer]";

function setStatus(viewer, message, state) {
  const status = viewer.querySelector(".kirigami-viewer__status");
  if (!status) return;
  status.textContent = message;
  status.classList.remove("is-hidden", "is-error");
  if (state) status.classList.add(state);
}

function hideStatus(viewer) {
  const status = viewer.querySelector(".kirigami-viewer__status");
  if (status) status.classList.add("is-hidden");
}

function fail(viewer, message) {
  setStatus(viewer, message, "is-error");
  viewer.classList.add("is-unavailable");
}

function initViewer(viewer) {
  const stage = viewer.querySelector(".kirigami-viewer__stage");
  const canvas = viewer.querySelector("canvas");
  const resetButton = viewer.querySelector('[data-action="reset"]');
  const wireButton = viewer.querySelector('[data-action="wireframe"]');
  const spinButton = viewer.querySelector('[data-action="spin"]');

  if (!stage || !canvas) return;

  const objUrl = viewer.dataset.obj;
  const mtlUrl = viewer.dataset.mtl;
  if (!objUrl || !mtlUrl) {
    fail(viewer, "The 3D model paths are missing.");
    return;
  }

  let renderer;
  try {
    renderer = new THREE.WebGLRenderer({
      canvas,
      antialias: true,
      alpha: true,
      powerPreference: "high-performance",
    });
  } catch (error) {
    fail(viewer, "WebGL is not available in this browser, so the 3D model cannot be shown.");
    return;
  }

  renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
  renderer.outputColorSpace = THREE.SRGBColorSpace;
  renderer.setClearColor(0x000000, 0);

  const scene = new THREE.Scene();
  const camera = new THREE.PerspectiveCamera(35, 1, 0.05, 100);
  camera.up.set(0, 0, 1); // the model is z-up

  const controls = new OrbitControls(camera, canvas);
  controls.enableDamping = true;
  controls.dampingFactor = 0.08;
  controls.rotateSpeed = 0.85;
  controls.zoomSpeed = 0.9;
  controls.panSpeed = 0.8;
  controls.screenSpacePanning = true;
  controls.minDistance = 1.6;
  controls.maxDistance = 9;

  // Soft studio lighting. The materials in the MTL are pastel; a key light,
  // a fill light and a rim light keep the surface readable in both themes.
  scene.add(new THREE.HemisphereLight(0xffffff, 0x7d8794, 1.15));
  const keyLight = new THREE.DirectionalLight(0xffffff, 1.9);
  keyLight.position.set(3.5, -4.5, 6);
  scene.add(keyLight);
  const fillLight = new THREE.DirectionalLight(0xffffff, 0.7);
  fillLight.position.set(-5, 4, 2.5);
  scene.add(fillLight);
  const rimLight = new THREE.DirectionalLight(0xffffff, 0.55);
  rimLight.position.set(0, 4, -6);
  scene.add(rimLight);

  const modelGroup = new THREE.Group();
  scene.add(modelGroup);

  let loaded = false;
  let wireframe = false;
  let isVisible = true;
  let homePosition = new THREE.Vector3(2.3, -3.2, 2.2);
  let homeTarget = new THREE.Vector3(0, 0, 0);

  function applyMaterials(object) {
    object.traverse((child) => {
      if (!child.isMesh || !child.geometry) return;
      child.geometry.computeVertexNormals();
      child.geometry.computeBoundingSphere();
      const materials = Array.isArray(child.material) ? child.material : [child.material];
      materials.forEach((material) => {
        if (!material) return;
        material.side = THREE.DoubleSide;
        material.shininess = 28;
        material.specular = new THREE.Color(0x222222);
        // The surface is smooth; the thin principal/normal geometry reads
        // better with crisp facets.
        material.flatShading = material.name !== "surface";
        material.wireframe = wireframe;
        material.needsUpdate = true;
      });
    });
  }

  function fitCamera(object) {
    const box = new THREE.Box3().setFromObject(object);
    const center = box.getCenter(new THREE.Vector3());
    const size = box.getSize(new THREE.Vector3());
    object.position.sub(center);

    const maxDimension = Math.max(size.x, size.y, size.z) || 1;
    modelGroup.scale.setScalar(2.35 / maxDimension);

    const viewDirection = new THREE.Vector3(2.3, -3.2, 2.2).normalize();
    homePosition = viewDirection.multiplyScalar(3.55);
    homeTarget = new THREE.Vector3(0, 0, 0);
    camera.position.copy(homePosition);
    controls.target.copy(homeTarget);
    controls.update();
  }

  function onModelLoaded(object) {
    applyMaterials(object);
    modelGroup.add(object);
    fitCamera(object);
    loaded = true;
    hideStatus(viewer);
    viewer.classList.add("is-ready");
    if (isVisible) start();
  }

  function onLoadError(error) {
    console.error("Kirigami 3D model failed to load", error);
    fail(viewer, "The 3D model could not be loaded. You can still download the OBJ and MTL files below.");
  }

  const basePath = objUrl.slice(0, objUrl.lastIndexOf("/") + 1);
  const objFile = objUrl.slice(objUrl.lastIndexOf("/") + 1);
  const mtlFile = mtlUrl.slice(mtlUrl.lastIndexOf("/") + 1);
  const loadingManager = new THREE.LoadingManager();

  const mtlLoader = new MTLLoader(loadingManager).setPath(basePath);
  mtlLoader.load(
    mtlFile,
    (materials) => {
      materials.preload();
      const objLoader = new OBJLoader(loadingManager).setMaterials(materials).setPath(basePath);
      objLoader.load(objFile, onModelLoaded, undefined, onLoadError);
    },
    undefined,
    onLoadError
  );

  function resize() {
    const width = stage.clientWidth;
    const height = stage.clientHeight;
    if (!width || !height) return;
    renderer.setSize(width, height, false);
    camera.aspect = width / height;
    camera.updateProjectionMatrix();
  }

  const resizeObserver = new ResizeObserver(resize);
  resizeObserver.observe(stage);
  resize();

  let running = false;
  function tick() {
    controls.update();
    renderer.render(scene, camera);
  }

  function start() {
    if (running || !loaded) return;
    running = true;
    renderer.setAnimationLoop(tick);
  }

  function stop() {
    running = false;
    renderer.setAnimationLoop(null);
  }

  const visibilityObserver = new IntersectionObserver(
    (entries) => {
      entries.forEach((entry) => {
        isVisible = entry.isIntersecting;
        if (isVisible) start();
        else stop();
      });
    },
    { rootMargin: "200px" }
  );
  visibilityObserver.observe(stage);

  function setSpin(enabled) {
    controls.autoRotate = enabled;
    controls.autoRotateSpeed = 0.9;
    if (spinButton) {
      spinButton.setAttribute("aria-pressed", String(enabled));
      spinButton.textContent = enabled ? "Stop rotation" : "Auto-rotate";
    }
  }

  // Start still: a moving model can be distracting while reading. The button
  // starts a slow turn, and dragging the model stops it.
  setSpin(false);
  if (spinButton) {
    spinButton.addEventListener("click", () => setSpin(!controls.autoRotate));
  }

  controls.addEventListener("start", () => {
    if (controls.autoRotate) setSpin(false);
  });

  if (resetButton) {
    resetButton.addEventListener("click", () => {
      camera.position.copy(homePosition);
      camera.up.set(0, 0, 1);
      controls.target.copy(homeTarget);
      controls.update();
    });
  }

  if (wireButton) {
    wireButton.addEventListener("click", () => {
      wireframe = !wireframe;
      wireButton.setAttribute("aria-pressed", String(wireframe));
      modelGroup.traverse((child) => {
        if (!child.isMesh) return;
        const materials = Array.isArray(child.material) ? child.material : [child.material];
        materials.forEach((material) => {
          if (!material) return;
          material.wireframe = wireframe;
          material.needsUpdate = true;
        });
      });
    });
  }

  canvas.addEventListener("webglcontextlost", (event) => {
    event.preventDefault();
    stop();
    fail(viewer, "The 3D viewer lost its WebGL context. Reload the page to restore it.");
  });

  // A keyboard fallback for the two most useful actions. OrbitControls
  // handles pointer and touch input; these keys make the viewer reachable
  // without a mouse.
  canvas.setAttribute("tabindex", "0");
  canvas.addEventListener("keydown", (event) => {
    const step = 0.08;
    if (event.key === "ArrowLeft" || event.key === "ArrowRight") {
      event.preventDefault();
      const direction = event.key === "ArrowLeft" ? -1 : 1;
      const offset = camera.position.clone().sub(controls.target);
      offset.applyAxisAngle(camera.up, direction * step);
      camera.position.copy(controls.target).add(offset);
      controls.update();
    } else if (event.key === "ArrowUp" || event.key === "ArrowDown") {
      event.preventDefault();
      const direction = event.key === "ArrowUp" ? 1 : -1;
      const offset = camera.position.clone().sub(controls.target);
      const axis = new THREE.Vector3().crossVectors(camera.up, offset).normalize();
      offset.applyAxisAngle(axis, direction * step);
      camera.position.copy(controls.target).add(offset);
      controls.update();
    } else if (event.key === "r" || event.key === "R") {
      event.preventDefault();
      if (resetButton) resetButton.click();
    }
  });
}

document.querySelectorAll(VIEWER_SELECTOR).forEach(initViewer);
