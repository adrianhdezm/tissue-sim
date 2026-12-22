/**
 * PIF files (CompuCell3D initial conditions) of the projects in the library. They can be
 * megabytes, too large for the library in localStorage, so they live in IndexedDB, keyed
 * by a hash of their text: projects that share a file (an adapted project, a re-import)
 * share one copy. Without IndexedDB (tests, private modes) they stay in memory for the
 * session.
 */

const DB_NAME = 'tissuesim';
const STORE = 'pif';

export interface PifStore {
  /** Stores a PIF text; resolves to its key. */
  put(text: string): Promise<string>;
  /** The text stored under `key`, or `null`. */
  get(key: string): Promise<string | null>;
  delete(key: string): Promise<void>;
}

/** Key of a PIF text: its SHA-256 (hex), or a simple hash where Web Crypto is missing. */
export async function pifKey(text: string): Promise<string> {
  const bytes = new TextEncoder().encode(text);
  if (typeof crypto !== 'undefined' && 'subtle' in crypto) {
    const hash = await crypto.subtle.digest('SHA-256', bytes);
  const digest = new Uint8Array(hash);
    return `sha256-${Array.from(digest, (b) => b.toString(16).padStart(2, '0')).join('')}`;
  }
  let h = 2166136261;
  for (const b of bytes) {
    h = Math.imul(h ^ b, 16777619) >>> 0;
  }
  return `fnv-${h.toString(16)}-${String(bytes.length)}`;
}

export function memoryPifStore(): PifStore {
  const data = new Map<string, string>();
  return {
    async put(text) {
      const key = await pifKey(text);
      data.set(key, text);
      return key;
    },
    get: (key) => Promise.resolve(data.get(key) ?? null),
    delete: (key) => {
      data.delete(key);
      return Promise.resolve();
    },
  };
}

function request<T>(r: IDBRequest<T>): Promise<T> {
  return new Promise((resolve, reject) => {
    r.onsuccess = () => {
      resolve(r.result);
    };
    r.onerror = () => {
      reject(r.error ?? new Error('IndexedDB request failed'));
    };
  });
}

function indexedDbPifStore(factory: IDBFactory): PifStore {
  let db: Promise<IDBDatabase> | null = null;
  const open = (): Promise<IDBDatabase> => {
    db ??= new Promise((resolve, reject) => {
      const r = factory.open(DB_NAME, 1);
      r.onupgradeneeded = () => {
        r.result.createObjectStore(STORE);
      };
      r.onsuccess = () => {
        resolve(r.result);
      };
      r.onerror = () => {
        reject(r.error ?? new Error('could not open IndexedDB'));
      };
    });
    return db;
  };
  const store = async (mode: IDBTransactionMode) => (await open()).transaction(STORE, mode).objectStore(STORE);
  return {
    async put(text) {
      const key = await pifKey(text);
      await request((await store('readwrite')).put(text, key));
      return key;
    },
    async get(key) {
      const value = (await request((await store('readonly')).get(key))) as unknown;
      return typeof value === 'string' ? value : null;
    },
    async delete(key) {
      await request((await store('readwrite')).delete(key));
    },
  };
}

/** The browser's PIF store (IndexedDB), falling back to memory when IndexedDB fails. */
export function browserPifStore(): PifStore {
  const memory = memoryPifStore();
  let idb: PifStore | null = null;
  try {
    if (typeof indexedDB !== 'undefined') {
      idb = indexedDbPifStore(indexedDB);
    }
  } catch {
    idb = null;
  }
  if (!idb) {
    return memory;
  }
  const persistent = idb;
  return {
    async put(text) {
      const key = await memory.put(text);
      try {
        await persistent.put(text);
      } catch {
        // Kept in memory for this session only.
      }
      return key;
    },
    async get(key) {
      const kept = await memory.get(key);
      if (kept !== null) {
        return kept;
      }
      try {
        return await persistent.get(key);
      } catch {
        return null;
      }
    },
    async delete(key) {
      await memory.delete(key);
      try {
        await persistent.delete(key);
      } catch {
        // Nothing to clean up.
      }
    },
  };
}
