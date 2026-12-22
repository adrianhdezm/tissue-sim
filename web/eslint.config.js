import eslintReact from '@eslint-react/eslint-plugin';
import js from '@eslint/js';
import { defineConfig, globalIgnores } from 'eslint/config';
import jsxA11y from 'eslint-plugin-jsx-a11y-x';
import reactHooks from 'eslint-plugin-react-hooks';
import globals from 'globals';
import tseslint from 'typescript-eslint';

// ---------------------------------------------------------------------------------------
// Folder boundaries. Each folder of src/ may import only the folders below it:
//
//   main.tsx ─► router.tsx ─► layouts/, pages/ ─► components/ ─► hooks/ ─► services/ ─► simulation/
//                                                     │            │           │
//                                                     ▼            ▼           ▼
//                                              components/ui/    state/    renderers/
//                                                     │            │           │
//                                                     ▼            ▼           ▼
//                                                   lib/    ◄──  helpers/ ◄────┘
//
// Every folder but lib/ may import models/: the app's types, which import nothing else.
//
// Imports across folders use the `@/` alias, so a boundary is one pattern on the path.
// A later block replaces the whole `no-restricted-imports` rule for its files, so every
// block is built with `boundary()`, which keeps the rules all folders share.
// ---------------------------------------------------------------------------------------

/** Every file of src/: one import style across folders. */
const parentImport = {
  regex: '^\\.\\./',
  message: 'Import across folders with the `@/` alias, not a relative `../` path.',
};

/** Only the simulation folder talks to the worker and the WebAssembly build. */
const workerInternals = {
  regex: '(^@/simulation/(runner|simulation\\.worker)$|/wasm/)',
  message: 'The worker, its runner and the WebAssembly build are internal to simulation/: go through the services.',
};

/**
 * @param {string[]} files
 * @param {{ regex: string; message: string; allowTypeImports?: boolean }[]} patterns
 * @param {{ regex: string; message: string }[]} shared
 */
function boundary(files, patterns, shared = [parentImport, workerInternals]) {
  return {
    files,
    rules: {
      'no-restricted-imports': ['error', { patterns: [...shared, ...patterns] }],
    },
  };
}

const screens = { regex: '^@/(router$|layouts/|pages/)', message: 'Only the router imports pages and layouts.' };
const services = {
  regex: '^@/services/',
  message: 'The screen reaches a service through its hook, such as `useRunService()` (hooks/).',
  // Naming the type of what a hook gives is fine.
  allowTypeImports: true,
};
const react = { regex: '^(react|react-dom)(/|$)', message: 'Only the screen and its hooks use React.' };
const plainModules = {
  regex: '^@/(state|services|hooks|components|simulation)/|^@/(router|layouts|pages)',
  message: 'Helpers and renderers know nothing of the state, the services, the worker or the screen, so they can be tested on their own.',
};

export default defineConfig([
  globalIgnores(['dist/', 'wasm/', 'node_modules/', 'playwright-report/', 'test-results/']),
  js.configs.recommended,
  tseslint.configs.strictTypeChecked,
  tseslint.configs.stylisticTypeChecked,
  reactHooks.configs.flat['recommended-latest'],
  {
    languageOptions: {
      globals: globals.browser,
      parserOptions: { projectService: true, tsconfigRootDir: import.meta.dirname },
    },
    rules: {
      // Correctness
      // Braces around every body, even a one-line `if (done) return;`.
      curly: 'error',
      eqeqeq: ['error', 'smart'],
      'max-classes-per-file': ['error', 1],
      '@typescript-eslint/consistent-type-imports': ['error', { prefer: 'type-imports', fixStyle: 'inline-type-imports' }],
      '@typescript-eslint/no-unused-vars': [
        'error',
        { argsIgnorePattern: '^_', varsIgnorePattern: '^_', destructuredArrayIgnorePattern: '^_', ignoreRestSiblings: true },
      ],
      // A new action, status or mode must be handled by every `switch` over it.
      '@typescript-eslint/switch-exhaustiveness-check': ['error', { considerDefaultExhaustiveForUnions: true }],
      '@typescript-eslint/restrict-template-expressions': ['error', { allowNumber: true }],
      // `||` on a string also replaces the empty string, which is what a fallback name wants.
      '@typescript-eslint/prefer-nullish-coalescing': ['error', { ignorePrimitives: { string: true } }],
      // With `noUncheckedIndexedAccess`, every in-bounds typed-array/array index needs `!`;
      // banning it would force runtime checks into the rendering hot loops.
      '@typescript-eslint/no-non-null-assertion': 'off',
      // Event handlers passed to JSX may return promises (fire-and-forget actions).
      '@typescript-eslint/no-misused-promises': ['error', { checksVoidReturn: { attributes: false } }],

      // Clarity
      'no-else-return': 'error',
      'no-nested-ternary': 'error',
      'no-unneeded-ternary': 'error',
      'object-shorthand': 'error',
      'prefer-template': 'error',
      // A step hidden inside an expression is hard to read and to debug, so it gets a name first.
      'no-restricted-syntax': [
        'error',
        {
          selector: 'CallExpression > AwaitExpression.arguments, NewExpression > AwaitExpression.arguments',
          message: 'Await into a named const first, then pass the const.',
        },
        {
          // A call with no arguments, such as map.values(), starts no work worth naming.
          selector: 'ForOfStatement > CallExpression.right[arguments.length>0]',
          message: 'Name what the loop iterates in a const first, then loop over the const.',
        },
      ],

      // Size guardrails: when one fires, split the function or file rather than raising the
      // limit. Warnings for now; existing code still has some to work through.
      complexity: ['warn', 15],
      'max-depth': ['warn', 4],
      'max-lines-per-function': ['warn', 75],
      'max-statements': ['warn', 20],
      'max-params': ['warn', 4],
      'max-nested-callbacks': ['warn', 3],
      'max-lines': ['warn', { max: 400, skipBlankLines: true, skipComments: true }],
    },
  },
  {
    files: ['**/*.tsx'],
    extends: [eslintReact.configs['recommended-type-checked'], jsxA11y.configs.recommended],
    rules: {
      // Base UI's Switch renders a real control inside the label.
      'jsx-a11y-x/label-has-associated-control': ['error', { controlComponents: ['Switch'], depth: 3 }],
    },
  },
  {
    files: ['src/simulation/simulation.worker.ts'],
    languageOptions: { globals: globals.worker },
  },

  // Folder boundaries (see the diagram at the top).
  boundary(['src/**/*.{ts,tsx}'], []),
  boundary(
    ['src/simulation/**'],
    [{ regex: '^@/(?!simulation/|models/)', message: 'simulation/ imports nothing else of the app but its models.' }],
    // The worker loads the WebAssembly build from web/wasm/, outside src/ and its alias.
    [{ regex: '^\\.\\./(?!\\.\\./wasm/)', message: parentImport.message }],
  ),
  boundary(['src/models/**'], [{ regex: '^(?!\\./)', message: 'A model holds only types, and imports only other models.' }]),
  boundary(['src/helpers/**'], [react, plainModules, { regex: '^@/renderers/', message: 'Helpers are plain functions: they draw nothing.' }]),
  boundary(['src/renderers/**'], [react, plainModules]),
  boundary(['src/router.tsx'], [
    { regex: '^@/(?!layouts/|pages/|state/)', message: 'The router imports only layouts, pages and the state that picks the page.' },
  ]),
  boundary(['src/{layouts,pages}/**'], [
    { regex: '^@/(router$|layouts/)', message: 'A page is put in its layout by the router.' },
    services,
  ]),
  boundary(['src/components/**'], [screens, services]),
  boundary(['src/hooks/**'], [screens, { regex: '^@/components/', message: 'Hooks know nothing of the components.' }]),
  boundary(['src/services/**'], [react, screens, { regex: '^@/(hooks|components)/', message: 'Services know nothing of the screen.' }]),
  boundary(['src/state/**'], [screens, { regex: '^@/(services|hooks|components)/', message: 'State knows nothing of the services or the screen.' }]),
  boundary(['src/lib/**'], [{ regex: '^@/', message: 'lib/ knows nothing of this app.' }]),
  boundary(['src/components/ui/**'], [{ regex: '^@/(?!lib/|components/ui/|hooks/)', message: 'Primitives know only lib/, hooks/ and each other.' }]),

  {
    // A describe holds every case of a module; fakes may be several small classes.
    files: ['tests/**', 'e2e/**'],
    rules: {
      'max-classes-per-file': 'off',
      'max-lines-per-function': 'off',
      'max-nested-callbacks': 'off',
      'max-statements': 'off',
      // `expect(await …)` is the test runner's own idiom.
      'no-restricted-syntax': 'off',
    },
  },
  {
    // Written by the shadcn CLI in its own style; rewriting it would turn every registry update into a conflict.
    files: ['src/components/ui/**'],
    rules: {
      'max-lines': 'off',
      'max-lines-per-function': 'off',
      '@typescript-eslint/consistent-type-definitions': 'off',
      '@typescript-eslint/consistent-type-imports': 'off',
      // A primitive forwards its semantics: the component that uses it supplies the content and the label.
      'jsx-a11y-x/heading-has-content': 'off',
      'jsx-a11y-x/label-has-associated-control': 'off',
    },
  },
  {
    // The slice contexts live in one object keyed by slice name, read through `useSlice`.
    files: ['src/state/app-state.context.ts'],
    rules: { '@eslint-react/naming-convention-context-name': 'off' },
  },
  {
    files: ['eslint.config.js'],
    extends: [tseslint.configs.disableTypeChecked],
  },
]);
