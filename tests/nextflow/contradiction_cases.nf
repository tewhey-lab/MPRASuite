// Options that exclude each other, and the message they must give. Run by contradictions.nf.test.

include { contradictions } from '../../subworkflows/local/parameters'

workflow {
    def expected = new groovy.json.JsonSlurper().parse(file("${projectDir}/data/contradictions.json"))
    def failed = expected.cases.findAll { example -> contradictions(example.given)*.toString() != [example.workflow].findAll() }
    failed.each { example -> println("CASE ${example.name}\n  expected: ${example.workflow}\n  got:      ${contradictions(example.given)}") }

    def names = expected.values.keySet().toList()
    def refused = expected.refused.collectEntries { preset, _number ->
        def number = expected.values.values().toList().combinations().count { values ->
            contradictions([names, values].transpose().collectEntries() + [preset: preset])
        }
        return [preset, number]
    }
    if (failed || refused != expected.refused)
        error("wrong message for: ${failed*.name.join('; ')}. Refused combinations: ${refused}, expected ${expected.refused}")
}
