// Helpers shared by the infographics (issue #10, 0.2): the data files and the few words built from them.
import kernelsData from './kernels.json'
import factsData from './facts.json'

export interface Family { id: string; name: string; longName?: string; note: string; idea: string; param: string }
export interface Kernel { name: string; family: string; order: number; lo: number; hi: number; args: string[] }
export interface Compiler {
  name: string; version: string; tested: boolean; modes: string[]
  cells: Record<'host' | 'acc' | 'omp' | 'r4', [string, string]>
}

export const families = kernelsData.families as Family[]
export const kernels = kernelsData.kernels as Kernel[]
export const facts = factsData as typeof factsData & { compilers: Compiler[] }
export const orders = [1, 2, 3, 4, 5, 6, 7, 8, 9]

/** An offset with a true minus sign: -2 -> "−2". */
export function signed(n: number): string {
  return n < 0 ? '−' + String(-n) : String(n)
}

/** The kernel of a family at an order, if any. */
export function kernelAt(family: string, order: number): Kernel | undefined {
  return kernels.find((k) => k.family === family && k.order === order)
}

/** The variant names of a family at an order (facts.json), as printed: teno5_az -> "AZ", teno5_rbf_dr -> "RBF+DR". */
export function variantLabels(family: string, order: number): string[] {
  const table = (facts.variants as Record<string, Record<string, string[]>>)[family] ?? {}
  return (table[String(order)] ?? []).map((v) => {
    const suffix = v.replace(/^[a-z]+\d+_/, '')
    return suffix === 'opt' ? 'opt' : suffix.toUpperCase().replace(/_/g, '+')
  })
}

/** "a, b and c". */
export function listing(items: string[]): string {
  return items.length < 2 ? items.join('') : items.slice(0, -1).join(', ') + ' and ' + items[items.length - 1]
}

const WORDS = ['zero', 'one', 'two', 'three', 'four', 'five', 'six', 'seven', 'eight', 'nine', 'ten']
export function word(n: number): string {
  return WORDS[n] ?? String(n)
}
