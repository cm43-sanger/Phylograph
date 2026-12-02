nextflow.enable.types   = true

def loadFile ( val: Path, description: String )
{
    if ( ! val.exists() )
        error "$description does not exist: \"$val\""
    return val
}

def parseFile ( args: Map, name: String, description: String )
{
    def arg = args[name]
    def val = file(arg)
    if ( ! val.exists() )
        error "$description does not exist: \"$arg\""
    return val
}

def parsePositiveNumber ( args: Map, name: String, description: String )
{
    def arg = args[name]
    def val = -1.0
    if ( arg?.toString()?.isDouble() )
        val = arg as double
    if ( ( ! Double.isFinite(val) ) || val <= 0.0 )
        error "$description must be a positive number (got $arg)"
    return val
}

def parsePositiveInteger ( args: Map, name: String, description: String )
{
    def val = args[name] as Integer
    if ( val <= 0 )
        error "$description must be a positive integer (got $val)"
    return val
}

def emitIntermediate ( result, args: Map )
{
    return ( args.keep_intermediate && result != null ) ? result : channel.empty ( )
}

// A value as a channel, so it publishes like the other outputs
def emitValue ( value )
{
    return value.flatMap { f -> [f] }
}
