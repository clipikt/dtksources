# ArqParam - Herramientas paramétricas de arquitectura para SketchUp
# Autor: Claudio A. Pilustrelli
# Cargador de la extensión.

require 'sketchup.rb'
require 'extensions.rb'

module ArqParam
  PLUGIN_ID   = 'arq_param'.freeze
  PLUGIN_NAME = 'ArqParam - Arquitectura paramétrica'.freeze
  VERSION     = '0.87.80'.freeze
  RELEASE_DATE = '2026-12-04'.freeze
  AUTHOR      = 'Claudio A. Pilustrelli'.freeze

  unless file_loaded?(__FILE__)
    ex = SketchupExtension.new(PLUGIN_NAME, File.join(PLUGIN_ID, 'main'))
    ex.description = 'Muros multicapa y cortina, forjados, columnas, puertas, ventanas y escaleras paramétricas ' \
                     'al estilo BIM (Revit / ArchiCAD).'
    ex.version     = VERSION
    ex.creator     = AUTHOR
    ex.copyright   = "© #{RELEASE_DATE[0, 4]} #{AUTHOR}"
    Sketchup.register_extension(ex, true)
    file_loaded(__FILE__)
  end
end
