// Procedural WebAudio Implanter Soundscape + ElevenLabs Arcade Announcer
// Clean voice cutoff on quick retry so announcer clips never overlap new shots.

export class LindhardAudioEngine {
  constructor() {
    this.ctx = null;
    this.enabled = true;
    this.master = null;
    this.musicGain = null;
    this.sfxGain = null;
    this.voiceBuffers = new Map();
    this.loadingVoices = false;
    this.activeVoiceSrc = null;
    this.stepTimer = null;
    this.stepIndex = 0;
    this.pullOsc = null;
    this.pullGain = null;
  }

  _ensureContext() {
    if (this.ctx) {
      if (this.ctx.state === "suspended") {
        this.ctx.resume().catch(() => {});
      }
      return this.ctx;
    }
    const AC = window.AudioContext || window.webkitAudioContext;
    if (!AC) return null;
    const ctx = new AC();
    this.ctx = ctx;

    this.master = ctx.createGain();
    this.master.gain.value = this.enabled ? 0.85 : 0.0;
    this.master.connect(ctx.destination);

    this.musicGain = ctx.createGain();
    this.musicGain.gain.value = 0.14;
    this.musicGain.connect(this.master);

    this.sfxGain = ctx.createGain();
    this.sfxGain.gain.value = 0.72;
    this.sfxGain.connect(this.master);

    this._preloadVoices();
    return ctx;
  }

  async _preloadVoices() {
    if (this.loadingVoices || !this.ctx) return;
    this.loadingVoices = true;
    const files = [
      ["flawless", "./sfx/flawless-implant.mp3"],
      ["damaged", "./sfx/gate-damaged.mp3"],
    ];
    for (const [key, rel] of files) {
      try {
        const res = await fetch(new URL(rel, import.meta.url));
        if (!res.ok) continue;
        const buf = await res.arrayBuffer();
        const audioBuf = await this.ctx.decodeAudioData(buf);
        this.voiceBuffers.set(key, audioBuf);
      } catch (_) {
        // Graceful fallback to synth stingers if offline or blocked.
      }
    }
  }

  arm() {
    const ctx = this._ensureContext();
    if (!ctx) return;
    if (this.enabled && !this.stepTimer) {
      this._startPulseLoop();
    }
  }

  toggle() {
    this.enabled = !this.enabled;
    const ctx = this._ensureContext();
    if (ctx && this.master) {
      this.master.gain.setTargetAtTime(this.enabled ? 0.85 : 0.0, ctx.currentTime, 0.02);
    }
    if (!this.enabled) {
      this.stopVoice();
      this.endPull();
      this._stopPulseLoop();
    } else {
      this._startPulseLoop();
    }
    return this.enabled;
  }

  stopVoice() {
    if (this.activeVoiceSrc) {
      try {
        this.activeVoiceSrc.stop();
      } catch (_) {}
      this.activeVoiceSrc = null;
    }
  }

  _playVoice(key) {
    if (!this.enabled) return;
    const ctx = this._ensureContext();
    if (!ctx) return;
    const buf = this.voiceBuffers.get(key);
    if (!buf) return;
    this.stopVoice();
    const src = ctx.createBufferSource();
    src.buffer = buf;
    const g = ctx.createGain();
    g.gain.value = 0.95;
    src.connect(g);
    g.connect(this.sfxGain);
    src.onended = () => {
      if (this.activeVoiceSrc === src) this.activeVoiceSrc = null;
    };
    this.activeVoiceSrc = src;
    src.start();
  }

  _startPulseLoop() {
    if (this.stepTimer || !this.enabled) return;
    // Quiet nocturnal D-minor cleanroom bass pulse (108 BPM eighth notes)
    const notes = [73.42, 73.42, 87.31, 73.42, 110.0, 98.0, 87.31, 65.41];
    this.stepTimer = window.setInterval(() => {
      if (!this.enabled || !this.ctx || this.ctx.state !== "running") return;
      const now = this.ctx.currentTime;
      const freq = notes[this.stepIndex % notes.length];
      this.stepIndex += 1;

      const osc = this.ctx.createOscillator();
      const filt = this.ctx.createBiquadFilter();
      const g = this.ctx.createGain();
      osc.type = "sawtooth";
      osc.frequency.setValueAtTime(freq, now);

      filt.type = "lowpass";
      filt.frequency.setValueAtTime(290, now);
      filt.frequency.exponentialRampToValueAtTime(110, now + 0.22);

      g.gain.setValueAtTime(0.0001, now);
      g.gain.linearRampToValueAtTime(0.22, now + 0.015);
      g.gain.exponentialRampToValueAtTime(0.0001, now + 0.24);

      osc.connect(filt);
      filt.connect(g);
      g.connect(this.musicGain);
      osc.start(now);
      osc.stop(now + 0.26);
    }, 278);
  }

  _stopPulseLoop() {
    if (this.stepTimer) {
      clearInterval(this.stepTimer);
      this.stepTimer = null;
    }
  }

  // Elastic electrostatic tension hum while pulling back the slingshot
  updatePull(power01) {
    if (!this.enabled) return;
    const ctx = this._ensureContext();
    if (!ctx) return;
    const p = Math.max(0, Math.min(1, power01));
    const now = ctx.currentTime;
    if (!this.pullOsc) {
      const osc = ctx.createOscillator();
      const g = ctx.createGain();
      osc.type = "triangle";
      osc.frequency.setValueAtTime(120 + p * 260, now);
      g.gain.setValueAtTime(0.001, now);
      g.gain.linearRampToValueAtTime(0.08, now + 0.03);
      osc.connect(g);
      g.connect(this.sfxGain);
      osc.start(now);
      this.pullOsc = osc;
      this.pullGain = g;
    } else {
      this.pullOsc.frequency.setTargetAtTime(120 + p * 310, now, 0.025);
      this.pullGain.gain.setTargetAtTime(0.03 + p * 0.08, now, 0.025);
    }
  }

  endPull() {
    if (this.pullOsc && this.ctx) {
      const now = this.ctx.currentTime;
      try {
        this.pullGain.gain.setTargetAtTime(0.0001, now, 0.015);
        this.pullOsc.stop(now + 0.05);
      } catch (_) {}
    }
    this.pullOsc = null;
    this.pullGain = null;
  }

  // Launch sound scaled by ion mass (1 u H+ = high laser zip; 167 u Er+ = deep railgun cannon)
  playLaunch(massAmu, energyKev) {
    this.endPull();
    if (!this.enabled) return;
    const ctx = this._ensureContext();
    if (!ctx) return;
    const now = ctx.currentTime;
    const heavy = Math.min(1, Math.log10(Math.max(1, massAmu)) / 2.23);
    const startF = 680 - heavy * 470 + Math.min(180, energyKev * 0.8);
    const endF = 150 - heavy * 95;

    const osc = ctx.createOscillator();
    const g = this.ctx.createGain();
    osc.type = heavy > 0.65 ? "sawtooth" : "sine";
    osc.frequency.setValueAtTime(startF, now);
    osc.frequency.exponentialRampToValueAtTime(Math.max(42, endF), now + 0.24 + heavy * 0.14);

    g.gain.setValueAtTime(0.001, now);
    g.gain.linearRampToValueAtTime(0.28 + heavy * 0.12, now + 0.012);
    g.gain.exponentialRampToValueAtTime(0.0001, now + 0.28 + heavy * 0.16);

    osc.connect(g);
    g.connect(this.sfxGain);
    osc.start(now);
    osc.stop(now + 0.46);
  }

  // Cascade crystalline scatter / knock-on crackle
  playCascadeTick(massAmu, intensity = 0.5) {
    if (!this.enabled || !this.ctx || this.ctx.state !== "running") return;
    const now = this.ctx.currentTime;
    const heavy = Math.min(1, Math.log10(Math.max(1, massAmu)) / 2.23);
    const base = 1350 - heavy * 920 + (Math.random() - 0.5) * 260;

    const osc = this.ctx.createOscillator();
    const g = this.ctx.createGain();
    osc.type = "triangle";
    osc.frequency.setValueAtTime(Math.max(90, base), now);
    g.gain.setValueAtTime(0.04 * intensity, now);
    g.gain.exponentialRampToValueAtTime(0.0001, now + 0.045);
    osc.connect(g);
    g.connect(this.sfxGain);
    osc.start(now);
    osc.stop(now + 0.055);
  }

  // Pocket doped chime (extra 1.54 um shimmer for Erbium!)
  playPocketDoped(isErbium = false) {
    if (!this.enabled) return;
    const ctx = this._ensureContext();
    if (!ctx) return;
    const now = ctx.currentTime;
    const chord = isErbium ? [587.33, 880.0, 1174.66, 1479.98] : [523.25, 659.25, 783.99];
    chord.forEach((f, idx) => {
      const osc = ctx.createOscillator();
      const g = ctx.createGain();
      osc.type = "sine";
      osc.frequency.setValueAtTime(f, now + idx * 0.045);
      g.gain.setValueAtTime(0.0001, now + idx * 0.045);
      g.gain.linearRampToValueAtTime(0.16, now + idx * 0.045 + 0.015);
      g.gain.exponentialRampToValueAtTime(0.0001, now + idx * 0.045 + 0.36);
      osc.connect(g);
      g.connect(this.sfxGain);
      osc.start(now + idx * 0.045);
      osc.stop(now + idx * 0.045 + 0.39);
    });
  }

  playFlawless() {
    this.playPocketDoped(true);
    this._playVoice("flawless");
  }

  playOxideDamaged() {
    if (!this.enabled) return;
    const ctx = this._ensureContext();
    if (!ctx) return;
    const now = ctx.currentTime;
    const osc = ctx.createOscillator();
    const g = this.ctx.createGain();
    osc.type = "sawtooth";
    osc.frequency.setValueAtTime(145, now);
    osc.frequency.linearRampToValueAtTime(62, now + 0.32);
    g.gain.setValueAtTime(0.24, now);
    g.gain.exponentialRampToValueAtTime(0.0001, now + 0.35);
    osc.connect(g);
    g.connect(this.sfxGain);
    osc.start(now);
    osc.stop(now + 0.37);
    this._playVoice("damaged");
  }
}
